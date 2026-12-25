# Pair motion and pair lifts on 58, 74 and 90 electrons (2D electron gas)

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron, errors one standard error. Claim: X-pair-terms-larger-cells. The state, the trainer and the training rule are from the thread "Plan new physics for new records" (branch `claude/project-thread-g5l0gb`, folder `qmbl-heg2d-pair-motion`, commit 434cf4f7).

## Results

| Cell | New state | Best open entry before | Lowest energy with ordinary backflow zeros |
|---|---:|---:|---:|
| 58 electrons, rs 30 | **-31973.7 ± 0.2** (one full run, official sampler) | -31842.2 ± 5.2 | -31956.8 ± 1.8 |
| 58 electrons, rs 50 | **-19819.4 ± 0.1** (one full run, official sampler) | -19778.3 ± 0.8 (our own measurement) | not known |
| 74 electrons, rs 30 | **-31971.2 ± 0.2** (one full run, official sampler) | -31907.4 ± 0.2 | -31959.2 ± 2.8 |
| 74 electrons, rs 50 | **-19817.2 ± 0.1** (one full run, official sampler) | -19751.4 ± 1.7 | not known |
| 74 electrons, rs 5 | **-150244.5 ± 2.3** (one full run, official sampler) | -150111.6 ± 2.5 | not known |
| 90 electrons, rs 30 | **-31966.5 ± 0.2** (one full run, official sampler) | -31905.0 ± 0.7 | not known |
| 74 electrons, rs 10 | **-85618.4 ± 1.5** (one full run, official sampler) | -85566.7 ± 1.0 | not known (58 electrons: -85503 ± 6) |
| 74 electrons, rs 20 | **-46386.3 ± 0.4** (one full run, official sampler) | -46295.5 ± 0.7 | -46358.3 ± 2.9 |

Our own sampler, from uniform random starts, gives -31973.5 ± 0.1 and -19819.25 ± 0.07 for the two 58-electron states, -150242.4 ± 2.0, -85618.6 ± 0.7, -46385.4 ± 0.2, -31971.3 ± 0.1 and -19817.2 ± 0.1 for 74 electrons at rs 5, 10, 20, 30 and 50, and -31966.5 ± 0.1 for 90. The full runs pass every gate; at rs 50 they warn about R-hat (1.026 and 1.044), the tails and the modes. At 58 electrons, rs 50, 2 of 8,192 random starts stayed trapped, without weight in the energy.

## What we learned at 58 electrons, rs 30

| State | Energy | S^2 |
|---|---:|---:|
| ordinary training, from 58 electrons at rs 20, terms added from zero | about -31959 | 14 ± 1.5 |
| ordinary training, from 26 electrons at rs 30 | -31966.6 ± 0.3 | 9.5 ± 1.0 |
| the same, then 52 curvature-scaled steps | about -31969.3 | 5 to 8 |
| curvature-scaled steps, from the 42-electron singlet | -31971.0 ± 0.3 (full run) | about 1 |
| the same, all lifts by one rule | -31973.7 ± 0.2 (full run) | 1 to 3 |

- **The gain per electron holds with size:** 12 ± 3 below the ordinary zeros at 74 electrons (28 ± 3 at rs 20), 17 ± 2 at 58, 16 at 42, 18 at 26.
- **The start matters more than the number of steps.** A start with the wrong spin stays partly wrong.
- **Ordinary training gets the spins wrong at low density.** The longest wave of the spin density (free electrons: 0.69) came out as 1.67 after ordinary training and 0.51 after the curvature-scaled steps. At rs 50 ordinary training gave 3.1. The density itself hardly changed.

Trapped electrons: 1 of 10,240 uniform random starts stayed in a tight cluster in the second-round state, without weight in the energy; 0 of 2,048 in the final state.

## Total spin against density

S^2 of the trained states, 0 in a singlet, from swaps of an up and a down electron during the second half of the training:

| | rs 5 | rs 10 | rs 20 | rs 30 | rs 50 |
|---|---:|---:|---:|---:|---:|
| 58 electrons | | | | 1.4 ± 0.2 | 5.1 ± 0.4 |
| 74 electrons | 0.2 ± 0.1 | 0.4 ± 0.2 | 0.7 ± 0.3 | 1.0 ± 0.2 | 2.4 ± 0.3 |
| 90 electrons | | | | 1.3 ± 0.4 | |

The form holds no exact singlet, and what is left of other spins grows as the gas thins out. At rs 50 it no longer shows in the energy: 58 electrons trained from the 74-electron state came to S^2 = 3.1 ± 0.6 and the same energy within 0.3.

## How often the new terms change the sign

The factor 1 + x has one sign in 97 to 99% of the positions a trained state visits, and the other in 1 to 3% (`tools/sgn.py`, 512 positions per cell, all eight cells). The common sign is negative: the sum outweighs the 1. After a carry to another size this share is worth a look, because x is a sum that grows with the number of electrons (found by the thread "Train electron gas across sizes": 27% in one carried state, which cost 1,000 per electron).

## Cost at larger sizes

- The official run needs `OPENBLAS_NUM_THREADS=1`. JAX takes determinants from OpenBLAS, whose threads slow batches of matrices above about 32 x 32 down: 57 ms per log psi at 74 electrons with the default, 6 ms with one thread, 4 ms at 58 electrons either way. The numbers are the same.
- One Newton step with 4,096 walkers takes about 50 s at 74 electrons and 100 s at 90 on four shared cores.

## Files

`runs/`: logs of each cell. `tools/`: the scripts around the trainer (`s2.py` total spin from all swaps, `rnd.py` random starts, `meas.py` energies by own sampling). Paths are for the machine they ran on.
