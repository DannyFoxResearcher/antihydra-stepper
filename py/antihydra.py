# Computed 600'000'000 steps in 60 seconds.

# Compilation: CFLAGS="-O3 -march=native" python -m nuitka --onefile --lto=yes --include-package=email --include-package=importlib --include-package=tempfile --include-distribution-metadata=gmpy2 --python-flag=no_asserts,no_docstrings,no_warnings --output-filename=antihydra antihydra.py

import time
from gmpy2.gmpy2 import mpz, f_divmod_2exp

def antihydra():
    MAX_LEVEL = 32
    TARGET_STEPS = 275_000_000_000

    h = mpz(8)
    c = 0
    
    m = 16

    table_pow3 = [0] * MAX_LEVEL
    table_pow3[4] = mpz(3) ** 16
    for lvl in range(5, 21):
        table_pow3[lvl] = table_pow3[lvl - 1] * table_pow3[lvl - 1]
    max_init_lvl = 20

    table_L = []
    table_deltac = []

    steps = 0

    for x in range(1 << m):
        tempx = x
        deltac = 0
        for y in range(m):
            deltac += (tempx & 0b1)*(-3) + 2
            tempx += tempx >> 1
        table_L.append(tempx)
        table_deltac.append(deltac)

    def step_block(L, lvl):
        nonlocal steps
        if lvl == 4:
           return table_L[L], table_deltac[L]
        else:
            half_lvl = lvl - 1
            half_shift = 1 << half_lvl

            L, LWR = f_divmod_2exp(L, half_shift)
            LWR_NEXT, deltac1 = step_block(LWR, half_lvl)
            del LWR
            L *= table_pow3[half_lvl]
            L += LWR_NEXT
            del LWR_NEXT

            L, LWR = f_divmod_2exp(L, half_shift)
            LWR_NEXT, deltac2 = step_block(LWR, half_lvl)
            del LWR
            L *= table_pow3[half_lvl]
            L += LWR_NEXT
            del LWR_NEXT          

            if lvl == 28:
                steps += 1 << 28
                midtime = time.time() - starttime
                print(f"Steps computed: {steps:,} in {midtime:.3f}s.")

            return L, deltac1 + deltac2
    
    global init_duration
    init_duration = time.time() - init_start
    print(f"===-==--=--- Initialization completed in {init_duration:.3f}s. ---=--==-===")

    global starttime
    starttime = time.time()

    while steps < TARGET_STEPS:
        remaining_steps = TARGET_STEPS - steps
        curr_lvl = 0

        if h.bit_length() > remaining_steps:
            discard, h = f_divmod_2exp(h, remaining_steps)
            del discard

        if c <= 4096 or remaining_steps < 4096:
            run_steps = min(4096, remaining_steps)
            h, L = f_divmod_2exp(h, run_steps)
            for i in range(run_steps):
                c += (L & 0b1)*(-3) + 2
                L += L >> 1
                if c < 0:
                    return steps + i + 1, True
            if run_steps == 4096:
                h *= table_pow3[12]
            else:
                h *= mpz(3) ** run_steps
            h += L
            del L
            steps += run_steps
        else:
            curr_lvl = min(MAX_LEVEL, c.bit_length() - 1, remaining_steps.bit_length() - 1)

            needed_pow_lvl = min(curr_lvl, MAX_LEVEL - 1)
            while max_init_lvl < needed_pow_lvl:
                max_init_lvl += 1
                table_pow3[max_init_lvl] = table_pow3[max_init_lvl - 1] * table_pow3[max_init_lvl - 1]

            curr_k = 1 << curr_lvl
            h, L = f_divmod_2exp(h, curr_k)
            L, deltac = step_block(L, curr_lvl)
            c += deltac
            if curr_lvl == MAX_LEVEL:
                h *= table_pow3[MAX_LEVEL - 1]
                h *= table_pow3[MAX_LEVEL - 1]
            else:
                h *= table_pow3[curr_lvl]
            h += L
            del L
            if curr_lvl < 28:
                steps += curr_k
        if curr_lvl < 28:
            midtime = time.time() - starttime
            print(f"Steps computed: {steps:,} in {midtime:.3f}s.")

    return steps, False

init_start = time.time()
starttime = 0

total_steps, halted = antihydra()

endtime = time.time() - starttime

if halted:
    print(f"Antihydra halts. Stopped at {total_steps:_} steps and took {endtime:.3f} seconds.")
else:
    print(f"Antihydra does not halt in the first {total_steps:_} steps. Time taken: {endtime:.3f} seconds.")
