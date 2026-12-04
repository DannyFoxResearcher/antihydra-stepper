# Computed 34'000'000 steps in 60 seconds.

import time
import gmpy2
from gmpy2 import mpz

starttime = time.time()
def antihydra():
    h = mpz(8)
    c = 0
    k = 4096
    kmask = (1 << k) - 1
    k3 = mpz(3)**k
    steps = 0
    batch = 100000 // k
    printbatch = batch * k

    while True:
        if c <= printbatch:
            for i in range(batch):
                
                L = h & (kmask)
                for j in range(k):
                    c += (L & 0b1)*(-3) + 2
                    L += L >> 1

                    if c < 0:
                        return steps + i * k + j + 1
                h = (h >> k) * k3 + L
        else:
            for i in range(batch):

                L = h & (kmask)
                for j in range(k):
                    c += (L & 0b1)*(-3) + 2
                    L += L >> 1
                h = (h >> k) * k3 + L

        steps += printbatch
        midtime = time.time() - starttime
        print(f"Steps computed: {steps} in {midtime}s.")

total_steps = antihydra()

endtime = time.time() - starttime
print(f"Antihydra halts. Stopped at {total_steps} steps and took {endtime} seconds.")

