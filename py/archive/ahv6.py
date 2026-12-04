# Computed 600'000'000 steps in 60 seconds.

# Compilation: CFLAGS="-O3 -march=native" python -m nuitka --onefile --lto=yes --include-package=email --include-package=importlib --include-package=tempfile --include-distribution-metadata=gmpy2 --python-flag=no_asserts,no_docstrings,no_warnings --output-filename=antihydra antihydra.py

import time
from gmpy2.gmpy2 import mpz

def antihydra():
    MAX_LEVEL = 28

    h = mpz(8)
    c = 0
    
    k = 1 <<MAX_LEVEL
    m = 16

    table_masks = [0] * (MAX_LEVEL + 1)
    table_pow3 = [0] * (MAX_LEVEL + 1)

    kdivm = k // m

    table_L = []
    table_deltac = []

    steps = 0

    for lvl in range(4, 13):
        table_masks[lvl] = (mpz(1) << (1 << lvl)) - 1
    
    table_pow3[4] = mpz(3) ** 16
    for lvl in range(5, 13):
        table_pow3[lvl] = table_pow3[lvl - 1] * table_pow3[lvl - 1]

    max_init_lvl = 12

    for x in range(1 << m):
        tempx = x
        deltac = 0
        for y in range(m):
            deltac += (tempx & 0b1)*(-3) + 2
            tempx += tempx >> 1
        table_L.append(tempx)
        table_deltac.append(deltac)

    def step_block(L, lvl):
        if lvl == 4:
           return table_L[L], table_deltac[L]
        else:
            half_lvl = lvl - 1
            half_shift = 1 << half_lvl

            LWR = L & table_masks[half_lvl]
            LWR_NEXT, deltac1 = step_block(LWR, half_lvl)
            L = (L >> half_shift) * table_pow3[half_lvl] + LWR_NEXT

            LWR = L & table_masks[half_lvl]
            LWR_NEXT, deltac2 = step_block(LWR, half_lvl)
            L = (L >> half_shift) * table_pow3[half_lvl] + LWR_NEXT
            
            return L, deltac1 + deltac2

    init_time = time.time() - starttime
    print(f"===-==--=--- Precomputed table in {init_time:.3f}s. ---=--==-===")

    while True:
        curr_lvl = 0
        if c <= 4096: 
            L = h & table_masks[12]
            for i in range(4096):
                c += (L & 0b1)*(-3) + 2
                L += L >> 1
                if c < 0:
                    return steps + i + 1
            h = (h >> 4096) * table_pow3[12] + L
            steps += 4096
        else:
            curr_lvl = min(MAX_LEVEL, c.bit_length() - 1)
            
            while max_init_lvl < curr_lvl:
                max_init_lvl += 1
                table_masks[max_init_lvl] = (mpz(1) << (1 << max_init_lvl)) - 1
                table_pow3[max_init_lvl] = table_pow3[max_init_lvl - 1] * table_pow3[max_init_lvl - 1]

            curr_k = 1 << curr_lvl
            L = h & table_masks[curr_lvl]
            L, deltac = step_block(L, curr_lvl)
            c += deltac
            h = (h >> curr_k) * table_pow3[curr_lvl] + L
            steps += curr_k

        midtime = time.time() - starttime
        print(f"Steps computed: {steps:,} in {midtime:.3f}s.")

starttime = time.time()

total_steps = antihydra()

endtime = time.time() - starttime

print(f"Antihydra halts. Stopped at {total_steps} steps and took {endtime} seconds.")

