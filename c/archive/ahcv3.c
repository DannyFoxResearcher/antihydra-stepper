// Compilation: gcc -O3 -march=native -flto antihydra.c -o antihydra -lgmp

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <time.h>
#include <gmp.h>

#define MAX_LEVEL 32
static unsigned long long TARGET_STEPS = 275000000000ULL;

typedef struct {
	uint32_t L;
	int32_t deltac;
} LookupEntry;

// MAX_LEVEL + 1 prevents an out-of-bounds write when curr_lvl == MAX_LEVEL (32)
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

// Computes 64 steps (lvl 6) purely in 128-bit registers and writes directly to GMP limbs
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

// Modifies L in-place and returns deltac
static long long step_block(mpz_t L, int lvl) {
	if (lvl == 7) {
		// Fast hot-path base case: grab lowest 64-bit limb directly without mpz_tdiv_r_2exp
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

		long long deltac1 = step_block(table_lvl_LWR[lvl], half_lvl);
		mpz_mul(L, L, table_pow3[half_lvl]);
		mpz_add(L, L, table_lvl_LWR[lvl]);

		mpz_tdiv_r_2exp(table_lvl_LWR[lvl], L, half_shift);
		mpz_tdiv_q_2exp(L, L, half_shift);

		long long deltac2 = step_block(table_lvl_LWR[lvl], half_lvl);
		mpz_mul(L, L, table_pow3[half_lvl]);
		mpz_add(L, L, table_lvl_LWR[lvl]);

		if (lvl == 28) {
			steps += 1ULL << 28;
			double midtime = get_time() - starttime;
			printf("Steps computed: %llu in %.3fs.\n", steps, midtime);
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
	} else { // lvl == 4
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

	// Only initialize levels that are actually used (saves memory on unused lower indices)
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
				mpz_mul(h, h, table_pow3[12]);
			} else {
				mpz_ui_pow_ui(temp_pow3, 3, run_steps);
				mpz_mul(h, h, temp_pow3);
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

			if (curr_lvl == MAX_LEVEL) {
				mpz_mul(h, h, table_pow3[MAX_LEVEL - 1]);
				mpz_mul(h, h, table_pow3[MAX_LEVEL - 1]);
			} else {
				mpz_mul(h, h, table_pow3[curr_lvl]);
			}
			mpz_add(h, h, L);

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
