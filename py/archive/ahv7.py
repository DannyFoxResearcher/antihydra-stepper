# Computed 600'000'000 steps in 60 seconds.

# Compilation: CFLAGS="-O3 -march=native" python -m nuitka --onefile --lto=yes --include-package=email --include-package=importlib --include-package=tempfile --include-distribution-metadata=gmpy2 --python-flag=no_asserts,no_docstrings,no_warnings --output-filename=antihydra antihydra.py

import time
from gmpy2.gmpy2 import mpz, f_divmod_2exp

def antihydra():
    MAX_LEVEL = 30

    h = mpz(8)
    c = 0
    
    m = 16

    table_pow3 = [0] * 13

    table_L = []
    table_deltac = []

    steps = 0

    table_pow3 = [0] * (MAX_LEVEL + 1)
    table_pow3[4] = mpz(3) ** 16
    for lvl in range(5, MAX_LEVEL + 1):
        table_pow3[lvl] = table_pow3[lvl - 1] * table_pow3[lvl - 1]
    max_init_lvl = MAX_LEVEL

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

    while True:
        TARGET_STEPS = 275_000_000_000
        remaining_steps = TARGET_STEPS - steps
        curr_lvl = 0
        if h.bit_length() > remaining_steps:
            _, h = f_divmod_2exp(h, remaining_steps)
        if c <= 4096: 
            h, L = f_divmod_2exp(h, 4096)
            for i in range(4096):
                c += (L & 0b1)*(-3) + 2
                L += L >> 1
                if c < 0:
                    return steps + i + 1
            h *= table_pow3[12]
            h += L
            del L
            steps += 4096
        else:
            curr_lvl = min(MAX_LEVEL, c.bit_length() - 1)

            while max_init_lvl < curr_lvl:
                max_init_lvl += 1
                table_pow3.append(table_pow3[max_init_lvl - 1] * table_pow3[max_init_lvl - 1])

            curr_k = 1 << curr_lvl
            h, L = f_divmod_2exp(h, curr_k)
            L, deltac = step_block(L, curr_lvl)
            c += deltac
            h *= table_pow3[curr_lvl]
            h += L
            del L
            if curr_lvl < 28:
                steps += curr_k
        if curr_lvl < 28:
            midtime = time.time() - starttime
            print(f"Steps computed: {steps:,} in {midtime:.3f}s.")

starttime = time.time()

total_steps = antihydra()

endtime = time.time() - starttime

print(f"Antihydra halts. Stopped at {total_steps} steps and took {endtime} seconds.")

