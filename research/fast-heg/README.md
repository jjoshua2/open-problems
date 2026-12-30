# Fast full-budget verifier runs for electron-gas entries, on a CPU

Runs the official verifier's `score` on an entry at the full 65,536-sample budget in minutes instead of hours, and gives the same numbers.

The verifier's sampler, random numbers, Coulomb energy, statistics and gates are unmodified (v1.14.3, commit `83528b6`). A C++ kernel replaces two inner loops: log|psi| in the Metropolis moves, and the kinetic energy of the recorded samples.

## Does it give the official numbers?

| Run | Unmodified verifier | With the kernel |
|---|---|---|
| #39, seed 901, 4,096 samples | -0.0244971774717613 ± 2.3834168478688e-06 | -0.0244971774717613 ± 2.3834168478688e-06 |
| #22, seed 2841531597, 65,536 samples | -0.013480138668366504 ± 2.39872516576896e-07 | -0.013480138668366504 ± 2.39872516576896e-07 |
| #20, seed 1316535008, 65,536 samples | -0.019786832934606195 ± 5.224081702533175e-07 | -0.019786832934606195 ± 5.224081702533175e-07 |

The second and third official runs are the ones logged under Q-04 for 37 electrons at rs 75 and 42 at rs 50. The first of them took 35 minutes on 2 cores; the kernel took 11 minutes on one shared core. A random walk of 128 chains only stays identical over 65,536 samples if log|psi| agrees to rounding everywhere.

Every run also checks itself: the verifier's repeat gate compares the kernel's log|psi| with the entry's own JAX function in every block, and `kernel_check` in the scorecard compares kinetic energies.

## Which entries

| Kernel | States |
|---|---|
| `kernels/sjb2d.cpp` | 2D square cell, patunz-type states: three-body, bispectrum, angular and periodic-field layers, capped displacement, neural Jastrow and backflow, three-wave Jastrow, path layer, singlet pairing |
| `kernels/flow2d.cpp` | 2D square cell with the outer Gaussian flow (inverse of 8 Euler steps, one or two layers), also with the refitted amplitude layer and bounded three-electron term of #53, #93 and #110; the inverse steps are solved to 1e-14 with secant information carried from step to step |
| `kernels/crowd2d.cpp` | 2D square cell with four gated short-range blocks, vector fields, charge structure factor and crowding (#95, #141) |
| `kernels/flow26.cpp` | #15: 26 electrons at rs 50 with five nested inverse flows, triads and small networks |
| `kernels/pair26.cpp` | #42: 26 electrons at rs 30 with an explicit flow, node and edge networks, five pairing determinants and two pairs of Pfaffians |
| `kernels/modes3d.cpp` | #52: 3D cube with 14 electrons, one pairing determinant with orbital modes |
| `kernels/capped3d.cpp`, `cap3.py` | fcc states without a three-electron term (#127, #128): the shared verifier's compiled code (jjoshua2/verifier pull request 14, commit ae488c3). `capcheck.py` compares whole chains with `sjb3d.cpp`; one-electron moves are 3 to 7 times faster |
| `kernels/sjb3d.cpp` | 3D sc, fcc and bcc cells: plane-wave or Gaussian-site determinants, solid-harmonic three-body terms |

`kernels/hv.hpp` holds the forward-Laplacian building blocks. `par*.py` fill a kernel's parameters from the entry's own weights.

## Use

```bash
python prep.py 39                   # export code and weights of the entry in upstream PR 39, check the sha256
python kernels/check.py 39          # kernel against the entry's JAX function and the verifier's Laplacian
./runk.sh 39 12345 0                # score with seed 12345 on core 0; a killed run resumes from its .ck file
python report.py                    # combine() of the finished pairs, and a table
```

The paths at the top of the scripts are those of the machine they were written on. It needs AVX-512 and glibc 2.35 or newer.

## Both samplers

`./runk.sh PR SEED CORE --second` runs the second sampler, one-electron moves. Its warm-up is N times longer (a million moves at 226 electrons), so it is saved every four minutes in `.ck.burn`. It records the kernel's forward Laplacian, as the shared verifier does with a compiled kernel; `QFD=1` takes finite differences for every sample. `NT=3` shares the chains among three threads and leaves the numbers as they are. `ce.sh PR SAVEFILE` compares the kernel with the entry's own code by the shared verifier's `compare-evaluators`, on configurations of a running measurement. Cards of December 30 are in `runs-20261230/`.

## Crowded starts

`kernels/clump.py PR` puts one tight cluster of 3 to 60 electrons into an ordinary configuration, runs with small steps, and weighs a cluster that stays against the ordinary chains. The verifier's compression gate can miss such hidden weight. The test finds it in #158 (17 electrons within 0.33 rs), as the refit log of 2026-12-23 did with other code.

## Limits

- It is our own run, not the official measurement.
- For the outer-flow states the entry's JAX function is too slow for the gates, so those gates ask the kernel. The repeat gate still compares it with the entry in every block, and one sample's kinetic energy is checked against finite differences of the entry's own log psi.
- The compression gate asks for log|psi| of thousands of squeezed configurations. The kernel answers, and the entry's own function is asked for every 16th; any difference above 1e-7 sends the whole call to the entry. `compression_kernel` in the scorecard holds the counts.
- Not covered: the 3D 14-electron states at rs 40 to 90.

Prepared by an AI system (Claude), not checked by a person.
