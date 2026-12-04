// Compilation: gcc -O3 -march=native antihydra.c -o antihydra -lgmp

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <time.h>
#include <gmp.h>

#define MAX_LEVEL 32
unsigned long long TARGET_STEPS = 275000000000ULL;

// Shared variables (replaces Python's nonlocal / global)
mpz_t table_pow3[MAX_LEVEL];
uint32_t table_L[1 << 16];
int32_t table_deltac[1 << 16];

unsigned long long steps = 0;
double init_start = 0;
double init_duration = 0;
double starttime = 0;

// Equivalent to Python's time.time()
double get_time() {
	struct timespec ts;
	clock_gettime(CLOCK_MONOTONIC, &ts);
	return ts.tv_sec + ts.tv_nsec * 1e-9;
}

// Equivalent to Python's int.bit_length()
int bit_length(unsigned long long x) {
	int bits = 0;
	while (x > 0) {
		bits++;
		x >>= 1;
	}
	return bits;
}

// Modifies L in-place and returns deltac
long long step_block(mpz_t L, int lvl) {
	if (lvl == 4) {
		unsigned long idx = mpz_get_ui(L);
		mpz_set_ui(L, table_L[idx]);
		return table_deltac[idx];
	} else {
		int half_lvl = lvl - 1;
		mp_bitcnt_t half_shift = 1ULL << half_lvl;

		// First half: L, LWR = f_divmod_2exp(L, half_shift)
		// Note: get remainder (LWR) BEFORE overwriting L with the quotient
		mpz_t LWR;
		mpz_init(LWR);
		mpz_fdiv_r_2exp(LWR, L, half_shift);
		mpz_fdiv_q_2exp(L, L, half_shift);

		long long deltac1 = step_block(LWR, half_lvl);
		mpz_mul(L, L, table_pow3[half_lvl]);
		mpz_add(L, L, LWR);
		mpz_clear(LWR); // del LWR / del LWR_NEXT

		// Second half: L, LWR = f_divmod_2exp(L, half_shift)
		mpz_init(LWR);
		mpz_fdiv_r_2exp(LWR, L, half_shift);
		mpz_fdiv_q_2exp(L, L, half_shift);

		long long deltac2 = step_block(LWR, half_lvl);
		mpz_mul(L, L, table_pow3[half_lvl]);
		mpz_add(L, L, LWR);
		mpz_clear(LWR); // del LWR / del LWR_NEXT

		if (lvl == 28) {
			steps += 1ULL << 28;
			double midtime = get_time() - starttime;
			printf("Steps computed: %llu in %.3fs.\n", steps, midtime);
		}

		return deltac1 + deltac2;
	}
}

int antihydra(unsigned long long *out_steps) {
	mpz_t h;
	mpz_init_set_ui(h, 8);
	long long c = 0;

	int m = 16;

	for (int lvl = 0; lvl < MAX_LEVEL; lvl++) {
		mpz_init(table_pow3[lvl]);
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
		table_L[x] = tempx;
		table_deltac[x] = deltac;
	}

	init_duration = get_time() - init_start;
	printf("===-==--=--- Initialization completed in %.3fs. ---=--==-===\n", init_duration);

	starttime = get_time();

	while (steps < TARGET_STEPS) {
		unsigned long long remaining_steps = TARGET_STEPS - steps;
		int curr_lvl = 0;

		if (mpz_sizeinbase(h, 2) > remaining_steps) {
			// Keeps only the lowest remaining_steps bits of h in-place
			mpz_fdiv_r_2exp(h, h, remaining_steps);
		}

		if (c <= 4096 || remaining_steps < 4096) {
			unsigned long long run_steps = (remaining_steps < 4096) ? remaining_steps : 4096;

			mpz_t L, temp_shift;
			mpz_init(L);
			mpz_init(temp_shift);

			// h, L = f_divmod_2exp(h, run_steps)
			mpz_fdiv_r_2exp(L, h, run_steps);
			mpz_fdiv_q_2exp(h, h, run_steps);

			for (unsigned long long i = 0; i < run_steps; i++) {
				c += (long long)mpz_tstbit(L, 0) * (-3) + 2;
				mpz_fdiv_q_2exp(temp_shift, L, 1); // temp_shift = L >> 1
				mpz_add(L, L, temp_shift);         // L += temp_shift

				if (c < 0) {
					*out_steps = steps + i + 1;
					mpz_clear(L);
					mpz_clear(temp_shift);
					mpz_clear(h);
					return 1; // True (Halted)
				}
			}
			mpz_clear(temp_shift);

			if (run_steps == 4096) {
				mpz_mul(h, h, table_pow3[12]);
			} else {
				mpz_t temp_pow3;
				mpz_init(temp_pow3);
				mpz_ui_pow_ui(temp_pow3, 3, run_steps);
				mpz_mul(h, h, temp_pow3);
				mpz_clear(temp_pow3);
			}
			mpz_add(h, h, L);
			mpz_clear(L); // del L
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

			mpz_t L;
			mpz_init(L);
			// h, L = f_divmod_2exp(h, curr_k)
			mpz_fdiv_r_2exp(L, h, curr_k);
			mpz_fdiv_q_2exp(h, h, curr_k);

			long long deltac = step_block(L, curr_lvl);
			c += deltac;

			if (curr_lvl == MAX_LEVEL) {
				mpz_mul(h, h, table_pow3[MAX_LEVEL - 1]);
				mpz_mul(h, h, table_pow3[MAX_LEVEL - 1]);
			} else {
				mpz_mul(h, h, table_pow3[curr_lvl]);
			}
			mpz_add(h, h, L);
			mpz_clear(L); // del L

			if (curr_lvl < 28) {
				steps += curr_k;
			}
		}

		if (curr_lvl < 28) {
			double midtime = get_time() - starttime;
			printf("Steps computed: %llu in %.3fs.\n", steps, midtime);
		}
	}

	mpz_clear(h);
	*out_steps = steps;
	return 0; // False (Did not halt)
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
