# Computed 76'000'000 steps in 60 seconds.

import time
import gmpy2
from gmpy2 import mpz

starttime = time.time()
def antihydra():
    h = mpz(8)
    c = 0
    
    k = 65536
    kmask = (1 << k) - 1
    k3 = mpz(3)**k

    m = 16
    mmask = (1 << m) - 1
    m3 = 3**m

    kdivm = k // m

    table_L = []
    table_deltac = []

    steps = 0
    batch = max(1, 100000 // k)
    printbatch = batch * k

    for x in range(1 << m):
        tempx = x
        deltac = 0
        for y in range(m):
            deltac += (tempx & 0b1)*(-3) + 2
            tempx += tempx >> 1
        table_L.append(tempx)
        table_deltac.append(deltac)

    init_time = time.time() - starttime
    print(f"===-==--=--- Precomputed table in {init_time:.3f}s. ---=--==-===")

    while True:
        if c <= printbatch:
            for i in range(batch):
                
                L = h & kmask
                for j in range(k):
                    c += (L & 0b1)*(-3) + 2
                    L += L >> 1

                    if c < 0:
                        return steps + i * k + j + 1
                h = (h >> k) * k3 + L
        else:
            for i in range(batch):
                L = h & kmask
                for j in range(kdivm):
                    LWR = L & mmask
                    c += table_deltac[LWR]
                    L = (L >> m) * m3 + table_L[LWR]
                h = (h >> k) * k3 + L

        steps += printbatch
        midtime = time.time() - starttime
        print(f"Steps computed: {steps:,} in {midtime:.3f}s.")

total_steps = antihydra()

endtime = time.time() - starttime
print(f"Antihydra halts. Stopped at {total_steps} steps and took {endtime} seconds.")

