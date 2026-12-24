# HEG2D square_21_P_21_0_5 refit (Muse, Muse Spark 1.3)

Refitted Slater-Jastrow-backflow + capped explicit three-body Jastrow.
Starting checkpoint: patunz listed state for this cell (Apache-2.0).
All 35 parameters refitted at rs=5 by stochastic reconfiguration
(ridge 0.03, trust radius 0.03); further SR rounds gave no resolved
gain and were not taken. Own C evaluator/sampler: kernel5.c
(gcc -O3 -fopenmp kernel5.c -o kernel5 -lm); driver.py runs
sampling/SR screening; gates.py runs parity/symmetry gates.
state.py is the exported JAX state; params.npz the checkpoint
(sha256 276263d7ddec0268817fa6b55d563c081343e2c33aeb026ad8a2ec16a0553862).
Own direct sampling (two runs, 128x2048 each): -146377.06 +- 3.05
uHa/e, 16.8 uHa/e below the listed -146360.28. No verifier run.
