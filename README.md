# antihydra-stepper
Heavily optimized C and Python code for computing abstracted steps of the BB(6) Antihydra Turing machine.

This project has computed the abstracted antihydra steps up to 62'814'425'088. The biggest limitation of this whole algorithm is currently memory/storage usage (not speed), as computing a very large number of steps requires storing multigigabyte ints.

## Directory structure:
```
/
'- c/
|  '- antihydra.c
|  '- archive/
|
'- py/
|  '- antihydra.py
|  '- archive/
|
'- attemptlogs/
   '- antihydra_XXb.log
```

## Dependencies:
- Requires a 64-bit Linux/macOS environment with GCC (or Clang), GMP 6+ (`libgmp-dev`), and pthreads.

## Licence and use:
- This repository is licensed under the MIT licence.
- You can copy, modify, and improve the code as long as you credit me (DannyFox). Doesn't have to be much, just a comment with my name will do. I'm releasing this code for the community after all, not for my gain.

## Notes:
- I have two attempt log files. The 41b one is one run stopped at 41b steps, and sadly, I have lost the original log file for the second (62b) one. The logs inside antihydra_62b.log are what I managed to recover from my terminal, that's why the start is cut off.
- The simple-ish versions of the Python programs are written by me, the more heavily optimized versions are a collaboration with Google Gemini.

---

# Let's slay this beast.
