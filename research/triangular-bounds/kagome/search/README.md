# How the numbers in `../run.py` were found

Nothing here is needed for the proof. The search uses the folder `research/proved-bounds/entropy/` of branch `claude/project-thread-y4dqlj` (search program
and compiled two-sided path steps of the thread that proved -0.4465494 first). Set `KAG_ENT` to a copy of it that has `build/libwords.so`
(`words.cpp` compiled with `-O3 -march=native -fopenmp -shared -fPIC`) and `KAG_THREADS` to the number of threads.

1. `ksearch.py OUT.pkl 60 40`: finds L for the X_j of that certificate by the heavy ball L <- L + 2.9 (L' - L) + 0.5 (L - last L), then improves the X_j and the temperature
   together for 40 rounds (Anderson acceleration). The floating-point value went from -0.44612 to -0.44590 per site.
2. `final.py X OUT.pkl 2 1.5e-4 X.pkl`: turns the X_j into whole numbers. A coefficient between two levels of a Heisenberg model on the region is stored times
   sqrt((S+1)(p - q)/(ln p - ln q)), p and q the Gibbs weights at inverse temperature 2. At equal size this loses 2.5 times less than the weight (p q)^(1/4).
3. `fitL.py`, then `final.py L FIT.pkl 1 3e-3 START.pkl`: a start for the average of L from operators on two regions of 12 sites. `sched2.py` runs the converged L that the fit needs, and tests schedules.
4. `mkrun.py X.pkl START.pkl FOLDER` puts `part1.py` to `part4.py`, the schedule in `plan.txt` and the numbers together. `kfl2.py` offers the same parts as a module.

Things that cost time and are worth knowing:

* Two levels of a region can be exactly equal inside one symmetry class. Then the stored coefficients mean something else on another machine. Slightly unequal
  bonds in the model that defines the levels cure this (smallest gap 6e-6).
* The start for L must also count states of low weight (floor 0.1 of the largest rho^(1/4) in `fitL.py`). Without that the first rounds give an energy of -2.4.
* The last rounds must run in double precision, and a few rounds with step 1.8 and momentum 0.2 remove the noise that the long steps leave.
* Two overlaps (14 and 13 sites) are enough: at the optimum the density matrices agree on all other overlaps to 3e-4, and the entropy condition holds at the other rim sites by itself.
