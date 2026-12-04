# Computed 3'600'000 steps in 60 seconds.

import time
import gmpy2
from gmpy2 import mpz

starttime = time.time()
def antihydra():
    h = mpz(8)
    c = 0
    steps = 0
    while True:
        if c <= 100000:
            for i in range(100000):

                c += (h & 0b1)*(-3) + 2
                h += h >> 1

                if c < 0:
                    return steps + i + 1
        else:
            for i in range(100000):

                c += (h & 0b1)*(-3) + 2
                h += h >> 1                

        steps += 100000
        midtime = time.time() - starttime
        print(f"Steps computed: {steps} in {midtime}s.")

total_steps = antihydra()

endtime = time.time() - starttime
print(f"Antihydra halts. Stopped at {total_steps} steps and took {endtime} seconds.")

