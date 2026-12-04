# 2'060'000 steps in 60 seconds.

import time

starttime = time.time()
h = 8
c = 0
steps = 0
while c != -1:
    steps += 1

    if h & 0b1 == 0:
        c += 2
    else:
        c -= 1

    if pow(steps,1,10000) == 0:
        midtime = time.time() - starttime
        print(f"Steps computed: {steps} in {midtime}s.")

    h += h >> 1

endtime = time.time() - starttime
print(f"Antihydra halts. Stopped at {steps} steps and took {endtime} seconds.")
