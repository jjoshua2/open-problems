# Damping of stochastic reconfiguration, tested outside Ising

`jk.py` trains a filter-Jastrow state with a learned phase on the open L x L J1-J2 model (kernels in `jk.cpp`, built as `jkern.so`: `g++ -O3 -march=native -ffast-math -fopenmp -shared -fPIC jk.cpp -o jkern.so`; geometry from `../tfising-dmrg/vmcc.py`, which has to be on the Python path). `testjk.py` compares local energies and derivatives with an independent implementation on 4x4. `arms.sh` runs several dampings from one start on the same samples. `logs/` has every run.

J1-J2 energies are per site in S.S units, open 10x10, J2 = 0.6. Our DMRG energy there is -0.467855.

**J1-J2, 150 more steps from the same start, 2,048 samples, fresh samples (error 0.00007):**

| Damping | Seed 0 | Seed 1 |
|---|---|---|
| start | -0.459210 | -0.459402 |
| 1e-3 | -0.459551 | -0.459653 |
| 1e-4 | -0.459918 | -0.460084 |
| 1e-5 | -0.459993 | -0.459907 |
| 1e-6 | -0.459407, rises first | -0.460098, rises first |

After 500 steps: 1e-3 gives -0.460065 and -0.459944, 1e-5 gives -0.460377 and -0.460500.

**2D gas, 26 electrons at rs 5.** The damping of these trainers acts on a normalised matrix, usual value 2e-2 to 3e-2. `evalg.py`, `cmpg.py`, `armsg.sh` belong to the trainer of `qmbl-heg2d-iterated-backflow`, `damp2.sh` to the one of `qmbl-heg2d-pair-motion` (`../heg2d-26-rs5/train`). Microhartree per electron.

| State, steps | Usual | A tenth | About a thirtieth | A hundredth |
|---|---|---|---|---|
| repeated backflow, 40 steps, change on the same samples | 0 | -0.7 +- 2.3 | -3.6 +- 2.2 | |
| pair motion, 80 steps, two seeds | -150176.3, -150181.7 | -150178.8, -150177.6 | | -150166.8, -150168.4 (each +- 2.7) |
