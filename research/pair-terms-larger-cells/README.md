# Pair motion and pair lifts on 58, 74 and 90 electrons (2D electron gas)

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron, errors one standard error. Claim: X-pair-terms-larger-cells. The state, the trainer and the training rule are from the thread "Plan new physics for new records" (branch `claude/project-thread-g5l0gb`, folder `qmbl-heg2d-pair-motion`, commit 434cf4f7).

## Results

| Cell | New state | Best open entry before | Lowest energy with ordinary backflow zeros |
|---|---:|---:|---:|
| 58 electrons, rs 30 | **-31973.7 ± 0.2** (one full run, official sampler) | -31842.2 ± 5.2 | -31956.8 ± 1.8 |
| 58 electrons, rs 50 | **-19819.4 ± 0.1** (one full run, official sampler) | -19778.3 ± 0.8 (our own measurement) | not known |
| 74 electrons, rs 30 | -31971.6 ± 0.1 (last training steps; full run under way) | -31907.4 ± 0.2 | -31959.2 ± 2.8 |

74 electrons at rs 50 and 90 electrons at rs 30 are in progress.

Our own sampler, from uniform random starts, gives -31973.5 ± 0.1 and -19819.25 ± 0.07 for the two 58-electron states. The full runs pass every gate; at rs 50 they warn about R-hat (1.026), the tails and the modes. The total spin at rs 50 is still S^2 of about 5, so that state is not finished. 2 of 8,192 random starts stayed trapped there, without weight in the energy.

## What we learned at 58 electrons, rs 30

| State | Energy | S^2 |
|---|---:|---:|
| ordinary training, from 58 electrons at rs 20, terms added from zero | about -31959 | 14 ± 1.5 |
| ordinary training, from 26 electrons at rs 30 | -31966.6 ± 0.3 | 9.5 ± 1.0 |
| the same, then 52 curvature-scaled steps | about -31969.3 | 5 to 8 |
| curvature-scaled steps, from the 42-electron singlet | -31971.0 ± 0.3 (full run) | about 1 |
| the same, all lifts by one rule | -31973.7 ± 0.2 (full run) | 1 to 3 |

- **The gain per electron holds with size:** 17 ± 2 below the ordinary zeros at 58 electrons, 16 at 42, 18 at 26.
- **The start matters more than the number of steps.** A start with the wrong spin stays partly wrong.
- **Ordinary training gets the spins wrong at low density.** The longest wave of the spin density (free electrons: 0.69) came out as 1.67 after ordinary training and 0.51 after the curvature-scaled steps. At rs 50 ordinary training gave 3.1. The density itself hardly changed.

Trapped electrons: 1 of 10,240 uniform random starts stayed in a tight cluster in the second-round state, without weight in the energy; 0 of 2,048 in the final state.

## Files

`runs/`: logs of each cell. `tools/`: the scripts around the trainer (`s2.py` total spin from all swaps, `rnd.py` random starts, `meas.py` energies by own sampling). Paths are for the machine they ran on.
