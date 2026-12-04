// Compilation: gcc -O3 -march=native -flto antihydra.c -o antihydra -lgmp -lpthread

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <gmp.h>
#include <pthread.h>

#define MAX_LEVEL 32
static unsigned long long TARGET_STEPS = 275000000000ULL;

typedef struct {
	uint32_t L;
	int32_t deltac;
} LookupEntry;

static mpz_t table_pow3[MAX_LEVEL];
static mpz_t table_lvl_LWR[MAX_LEVEL + 1];
static LookupEntry table[1 << 16];

static unsigned long long steps = 0;
static double init_start = 0;
static double init_duration = 0;
static double starttime = 0;

static inline double get_time(void) {
	struct timespec ts;
	clock_gettime(CLOCK_MONOTONIC, &ts);
	return ts.tv_sec + ts.tv_nsec * 1e-9;
}

static inline int bit_length(unsigned long long x) {
	return x ? (64 - __builtin_clzll(x)) : 0;
}

static inline long long step_64(uint64_t val, mpz_t out) {
	uint32_t low1 = (uint32_t)(val & 0xFFFFU);
	__uint128_t mid1 = ((__uint128_t)(val >> 16)) * 43046721ULL + table[low1].L;

	uint32_t low2 = (uint32_t)(mid1 & 0xFFFFU);
	__uint128_t mid2 = (mid1 >> 16) * 43046721ULL + table[low2].L;

	uint32_t low3 = (uint32_t)(mid2 & 0xFFFFU);
	__uint128_t mid3 = (mid2 >> 16) * 43046721ULL + table[low3].L;

	uint32_t low4 = (uint32_t)(mid3 & 0xFFFFU);
	__uint128_t res = (mid3 >> 16) * 43046721ULL + table[low4].L;

	mp_limb_t *limbs = mpz_limbs_write(out, 2);
	limbs[0] = (mp_limb_t)res;
	limbs[1] = (mp_limb_t)(res >> 64);
	mpz_limbs_finish(out, 2);

	return (long long)table[low1].deltac + table[low2].deltac +
	       table[low3].deltac + table[low4].deltac;
}

typedef struct {
	mpz_ptr L;
	mpz_srcptr pow3;
} mul_arg_t;

static void *mul_worker(void *arg) {
	mul_arg_t *margs = (mul_arg_t *)arg;
	mpz_mul(margs->L, margs->L, margs->pow3);
	return NULL;
}

static void mul_h_chunked(mpz_t h, mpz_srcptr pow3) {
	if (mpz_sgn(h) == 0) {
		return;
	}

	// Use standard mpz_mul when h is smaller than 2 GB (2^34 bits)
	if (mpz_sizeinbase(h, 2) <= (1ULL << 34)) {
		mpz_mul(h, h, pow3);
		return;
	}

	mp_size_t hn = mpz_size(h);
	mp_size_t pn = mpz_size(pow3);
	mp_size_t max_out = hn + pn;

	// Expand h in-place (uses mremap for large allocations on Linux without doubling RAM)
	mp_limb_t *hp = mpz_limbs_modify(h, max_out);
	const mp_limb_t *pp = mpz_limbs_read(pow3);

	// Zero the newly extended upper limbs where carries and upper products will accumulate
	memset(hp + hn, 0, (size_t)pn * sizeof(mp_limb_t));

	// Process from top to bottom in 256 MB chunks (33,554,432 limbs of 8 bytes)
	const mp_size_t CHUNK_LIMBS = 1ULL << 25;
	mp_size_t max_chunk = (hn < CHUNK_LIMBS) ? hn : CHUNK_LIMBS;
	mp_limb_t *prod = (mp_limb_t *)malloc((size_t)(max_chunk + pn) * sizeof(mp_limb_t));
	if (!prod) {
		fprintf(stderr, "Memory allocation failed in mul_h_chunked.\n");
		exit(EXIT_FAILURE);
	}

	for (mp_size_t offset = hn; offset > 0; ) {
		mp_size_t clen = (offset >= CHUNK_LIMBS) ? CHUNK_LIMBS : offset;
		offset -= clen;

		// Multiply chunk hp[offset .. offset + clen - 1] by pow3
		if (clen >= pn) {
			mpn_mul(prod, hp + offset, clen, pp, pn);
		} else {
			mpn_mul(prod, pp, pn, hp + offset, clen);
		}

		// Replace the consumed chunk with the lower clen limbs of the product
		memcpy(hp + offset, prod, (size_t)clen * sizeof(mp_limb_t));

		// Add the upper pn limbs of the product into hp[offset + clen ..]
		mp_limb_t cy = mpn_add_n(hp + offset + clen, hp + offset + clen, prod + clen, pn);
		if (cy) {
			mpn_add_1(hp + offset + clen + pn, hp + offset + clen + pn, max_out - (offset + clen + pn), cy);
		}
	}

	free(prod);
	mpz_limbs_finish(h, max_out);
}

static long long step_block(mpz_t L, int lvl) {
	if (lvl == 7) {
		uint64_t low1 = mpz_getlimbn(L, 0);
		mpz_tdiv_q_2exp(L, L, 64);

		long long deltac1 = step_64(low1, table_lvl_LWR[7]);
		mpz_mul(L, L, table_pow3[6]);
		mpz_add(L, L, table_lvl_LWR[7]);

		uint64_t low2 = mpz_getlimbn(L, 0);
		mpz_tdiv_q_2exp(L, L, 64);

		long long deltac2 = step_64(low2, table_lvl_LWR[7]);
		mpz_mul(L, L, table_pow3[6]);
		mpz_add(L, L, table_lvl_LWR[7]);

		return deltac1 + deltac2;
	} else if (lvl > 7) {
		int half_lvl = lvl - 1;
		mp_bitcnt_t half_shift = 1ULL << half_lvl;

		mpz_tdiv_r_2exp(table_lvl_LWR[lvl], L, half_shift);
		mpz_tdiv_q_2exp(L, L, half_shift);

		long long deltac1;
		// Only levels >= 25 have big enough multiplications to justify pthread overhead.
		// Since only the main thread recurses, at most (MAX_LEVEL - 25 + 1) = 8 worker
		// threads can ever exist simultaneously (and at most 4 inside a level-28 block).
		if (lvl >= 25 && mpz_sgn(L) != 0) {
			pthread_t tid;
			mul_arg_t margs = { L, table_pow3[half_lvl] };
			if (pthread_create(&tid, NULL, mul_worker, &margs) == 0) {
				deltac1 = step_block(table_lvl_LWR[lvl], half_lvl);
				pthread_join(tid, NULL);
			} else {
				deltac1 = step_block(table_lvl_LWR[lvl], half_lvl);
				mpz_mul(L, L, table_pow3[half_lvl]);
			}
		} else {
			deltac1 = step_block(table_lvl_LWR[lvl], half_lvl);
			mpz_mul(L, L, table_pow3[half_lvl]);
		}
		mpz_add(L, L, table_lvl_LWR[lvl]);

		mpz_tdiv_r_2exp(table_lvl_LWR[lvl], L, half_shift);
		mpz_tdiv_q_2exp(L, L, half_shift);

		long long deltac2;
		if (lvl >= 25 && mpz_sgn(L) != 0) {
			pthread_t tid;
			mul_arg_t margs = { L, table_pow3[half_lvl] };
			if (pthread_create(&tid, NULL, mul_worker, &margs) == 0) {
				deltac2 = step_block(table_lvl_LWR[lvl], half_lvl);
				pthread_join(tid, NULL);
			} else {
				deltac2 = step_block(table_lvl_LWR[lvl], half_lvl);
				mpz_mul(L, L, table_pow3[half_lvl]);
			}
		} else {
			deltac2 = step_block(table_lvl_LWR[lvl], half_lvl);
			mpz_mul(L, L, table_pow3[half_lvl]);
		}
		mpz_add(L, L, table_lvl_LWR[lvl]);

		if (lvl == 28) {
			steps += 1ULL << 28;
			double midtime = get_time() - starttime;
			printf("Steps computed: %llu in %.3fs.\n", steps, midtime);
		}

		if (lvl >= 28) {
			mpz_realloc2(table_lvl_LWR[lvl], 64);
		}

		return deltac1 + deltac2;
	} else if (lvl == 6) {
		return step_64(mpz_getlimbn(L, 0), L);
	} else if (lvl == 5) {
		uint64_t val = mpz_getlimbn(L, 0);

		uint32_t low1 = (uint32_t)(val & 0xFFFFU);
		uint64_t mid = (val >> 16) * 43046721ULL + table[low1].L;

		uint32_t low2 = (uint32_t)(mid & 0xFFFFU);
		uint64_t res = (mid >> 16) * 43046721ULL + table[low2].L;

		mpz_set_ui(L, res);
		return (long long)table[low1].deltac + table[low2].deltac;
	} else {
		uint32_t idx = (uint32_t)mpz_getlimbn(L, 0);
		mpz_set_ui(L, table[idx].L);
		return table[idx].deltac;
	}
}

static int antihydra(unsigned long long *out_steps) {
	mpz_t h, L, temp_shift, temp_pow3;
	mpz_init_set_ui(h, 8);
	mpz_init(L);
	mpz_init(temp_shift);
	mpz_init(temp_pow3);

	long long c = 0;
	int m = 16;

	for (int lvl = 4; lvl < MAX_LEVEL; lvl++) {
		mpz_init(table_pow3[lvl]);
	}
	for (int lvl = 7; lvl <= MAX_LEVEL; lvl++) {
		mpz_init(table_lvl_LWR[lvl]);
	}

	mpz_ui_pow_ui(table_pow3[4], 3, 16);
	for (int lvl = 5; lvl < 21; lvl++) {
		mpz_mul(table_pow3[lvl], table_pow3[lvl - 1], table_pow3[lvl - 1]);
	}
	int max_init_lvl = 20;

	steps = 0;

	for (uint32_t x = 0; x < (1U << m); x++) {
		uint32_t tempx = x;
		int32_t deltac = 0;
		for (int y = 0; y < m; y++) {
			deltac += (int32_t)(tempx & 1) * (-3) + 2;
			tempx += tempx >> 1;
		}
		table[x].L = tempx;
		table[x].deltac = deltac;
	}

	init_duration = get_time() - init_start;
	printf("===-==--=--- Initialization completed in %.3fs. ---=--==-===\n", init_duration);

	starttime = get_time();
	int halted = 0;

	while (steps < TARGET_STEPS) {
		unsigned long long remaining_steps = TARGET_STEPS - steps;
		int curr_lvl = 0;

		if (mpz_sizeinbase(h, 2) > remaining_steps) {
			mpz_tdiv_r_2exp(h, h, remaining_steps);
		}

		if (c <= 4096 || remaining_steps < 4096) {
			unsigned long long run_steps = (remaining_steps < 4096) ? remaining_steps : 4096;

			mpz_tdiv_r_2exp(L, h, run_steps);
			mpz_tdiv_q_2exp(h, h, run_steps);

			for (unsigned long long i = 0; i < run_steps; i++) {
				c += (long long)mpz_tstbit(L, 0) * (-3) + 2;
				mpz_tdiv_q_2exp(temp_shift, L, 1);
				mpz_add(L, L, temp_shift);

				if (c < 0) {
					*out_steps = steps + i + 1;
					halted = 1;
					goto cleanup;
				}
			}

			if (run_steps == 4096) {
				mul_h_chunked(h, table_pow3[12]);
			} else {
				mpz_ui_pow_ui(temp_pow3, 3, run_steps);
				mul_h_chunked(h, temp_pow3);
			}
			mpz_add(h, h, L);
			steps += run_steps;
		} else {
			curr_lvl = MAX_LEVEL;
			int c_bits = bit_length((unsigned long long)c) - 1;
			int rem_bits = bit_length(remaining_steps) - 1;
			if (c_bits < curr_lvl) curr_lvl = c_bits;
			if (rem_bits < curr_lvl) curr_lvl = rem_bits;

			int needed_pow_lvl = (curr_lvl < MAX_LEVEL - 1) ? curr_lvl : (MAX_LEVEL - 1);
			while (max_init_lvl < needed_pow_lvl) {
				max_init_lvl += 1;
				mpz_mul(table_pow3[max_init_lvl], table_pow3[max_init_lvl - 1], table_pow3[max_init_lvl - 1]);
			}

			mp_bitcnt_t curr_k = 1ULL << curr_lvl;

			mpz_tdiv_r_2exp(L, h, curr_k);
			mpz_tdiv_q_2exp(h, h, curr_k);

			long long deltac = step_block(L, curr_lvl);
			c += deltac;

			if (curr_lvl >= 28 && mpz_sgn(h) != 0) {
				/* Free scratch buffers BEFORE the giant h multiplication */
				for (int i = 28; i <= MAX_LEVEL; i++) {
					mpz_realloc2(table_lvl_LWR[i], 64);
				}
			}

			if (curr_lvl == MAX_LEVEL) {
				mul_h_chunked(h, table_pow3[MAX_LEVEL - 1]);
				mul_h_chunked(h, table_pow3[MAX_LEVEL - 1]);
			} else {
				mul_h_chunked(h, table_pow3[curr_lvl]);
			}
			mpz_add(h, h, L);

			if (curr_lvl >= 28) {
				mpz_realloc2(L, 64);
			}

			if (curr_lvl < 28) {
				steps += curr_k;
			}
		}

		if (curr_lvl < 28) {
			double midtime = get_time() - starttime;
			printf("Steps computed: %llu in %.3fs.\n", steps, midtime);
		}
	}

	*out_steps = steps;

cleanup:
	mpz_clear(h);
	mpz_clear(L);
	mpz_clear(temp_shift);
	mpz_clear(temp_pow3);
	for (int lvl = 4; lvl < MAX_LEVEL; lvl++) {
		mpz_clear(table_pow3[lvl]);
	}
	for (int lvl = 7; lvl <= MAX_LEVEL; lvl++) {
		mpz_clear(table_lvl_LWR[lvl]);
	}
	return halted;
}

int main(int argc, char *argv[]) {
	if (argc > 1) {
		TARGET_STEPS = strtoull(argv[1], NULL, 10);
	}
	init_start = get_time();

	unsigned long long total_steps = 0;
	int halted = antihydra(&total_steps);

	double endtime = get_time() - starttime;

	if (halted) {
		printf("Antihydra halts. Stopped at %llu steps and took %.3f seconds.\n", total_steps, endtime);
	} else {
		printf("Antihydra does not halt in the first %llu steps. Time taken: %.3f seconds.\n", total_steps, endtime);
	}

	return 0;
}
