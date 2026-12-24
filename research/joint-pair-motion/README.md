# The pair-motion form of the 2D gas, one state for many sizes and densities

Prepared by an AI system (Claude), not checked by a person. Research only: own sampling, no official verifier run, no leaderboard entry. Energies are microhartree per electron, errors one standard error.

The form is that of `../../qmbl-heg2d-pair-motion`: three stages of backflow with small networks, times correlated motion of opposite-spin pairs, about 3,300 numbers per cell. Here one shared set of 7,020 numbers gives the state of any balanced closed-shell square between rs 9 and 34. Use `data/joint90.npz`, trained with a 90-electron cell too; `data/joint.npz` is the one before.

**Answer.** Joint training works, for density and for size. It needs a large cell in the training. With 26, 42, 58 and 90 electrons, 74 electrons, which it never saw, come out within 3.2 ± 1.1 (rs 20) and 1.8 ± 0.5 (rs 30) of states trained on those cells, and 114 electrons, larger than every trained size, 18 ± 2 below the state carried from one 42-electron cell. The first training, on 26 to 58 electrons, learned the density but gained only 0 to 7 at 74 and 114 electrons.

## How

A cell's numbers are linear in the shared ones, `theta(N, rs) = B sum_b phi_b Q_b + b` (`law.py`). B and b hold what is known: lengths in rs, exponent terms like sqrt(rs), the exact contact term, waves as functions of |k| rs, 12 numbers for all pair lifts at every size. Unknown is only how the rest depends on density, through 1, s, s^2 with s = ln(rs/30) (1, s inside the networks).

`joint.py` takes Newton steps with the measured curvature of the energy (`../../qmbl-heg2d-pair-motion/train/newton.py`), force and curvature averaged over the cells in the shared numbers, weights (rs/30)^1.5 / N. Training: 26 electrons twice, 42 twice and 58 once per step, each moving through its density range. 110 steps with size terms, then 60 without, about 1.3 hours on 4 cores.

## With 90 electrons in the training

60 more steps from `data/joint.npz` with 26, 42, 58 and 90 electrons once per step, density sweeping from rs 9 to 34 (42 minutes on 4 cores). No training on the cell itself. The tests and what counts as success were pushed before the run (claim X-joint-pair-motion-sizes): met.

| Electrons, rs | Before (26 to 58) | With 90 | Change | Alone |
|---|---:|---:|---:|---:|
| 74, 20 (size not trained) | -46366.2 ± 1.0 | -46381.4 ± 0.8 | -15.2 ± 1.3 | -46384.6 ± 0.7 (24 steps only) |
| 74, 30 (size not trained) | -31962.6 ± 0.5 | -31969.4 ± 0.4 | -6.8 ± 0.6 | -31971.2 ± 0.2 |
| 114, 20 (size not trained) | -46343.0 ± 1.1 | -46357.4 ± 0.9 | -14.4 ± 1.4 | none yet |
| 26, 20 | -46454.6 ± 1.1 | -46452.6 ± 1.2 | 2.0 ± 1.6 | -46454.9 ± 0.5 |
| 42, 20 | -46432.0 ± 0.8 | -46432.3 ± 0.8 | -0.3 ± 1.1 | -46432.6 ± 0.3 |
| 58, 10 | -85579.3 ± 2.2 | -85573.7 ± 2.6 | 5.6 ± 3.4 | none yet |
| 58, 30 | -31971.9 ± 0.4 | -31972.1 ± 0.4 | -0.2 ± 0.6 | -31973.7 ± 0.2 |

It is the large cell, not the extra steps: the 60 steps before, without it, did not lower 74 electrons at rs 20. What was missing is spread over the whole state. Moving any one group of numbers of the old state to its trained value at 74 electrons, rs 20 recovers only part of the 17: pair functions 10, backflow with its networks 14, waves 5.

## Results of the first training (26 to 58 electrons), no training on the cell itself

"Carried" is the trained state of 42 electrons at rs 30, moved by the same rules. "Alone" is the state trained for that cell by other threads, mostly from official runs; 74 electrons at rs 20 is from the short training below.

| Electrons, rs | Joint | Carried | Joint minus carried | Alone | Open entry |
|---|---:|---:|---:|---:|---:|
| 26, 10 | -85729.5 ± 3.4 | not run |  | -85737.8 ± 1.2 |  |
| 26, 20 | -46454.6 ± 1.1 | -46427.7 ± 2.3 | -26.9 ± 2.5 | -46454.9 ± 0.5 |  |
| 26, 30 | -32013.9 ± 0.6 | not run |  | -32015.0 ± 0.3 |  |
| 42, 10 | -85782.9 ± 2.3 | not run |  | -85783 ± 1 |  |
| 42, 20 | -46432.0 ± 0.8 | -46420.4 ± 1.3 | -11.6 ± 1.6 | -46432.6 ± 0.3 |  |
| 42, 30 | -31994.0 ± 0.4 | its own source |  | -31993.7 ± 0.2 |  |
| 58, 10 | -85579.3 ± 2.2 | -85351.0 ± 8.8 | -228.3 ± 9.1 | none yet | -85253.8 |
| 58, 30 | -31971.9 ± 0.4 | -31965.1 ± 0.6 | -6.8 ± 0.7 | -31973.7 ± 0.2 | -31842.2 |
| 74, 20 | -46366.2 ± 1.0 | -46358.9 ± 1.4 | -7.2 ± 1.7 | -46384.6 ± 0.7 (24 steps only) | -46294.6 |
| 74, 30 | -31962.6 ± 0.5 | -31962.9 ± 0.6 | 0.4 ± 0.8 | -31971.2 ± 0.2 | -31907.4 |
| 114, 20 | -46343.0 ± 1.1 | -46339.1 ± 1.5 | -3.9 ± 1.9 | none yet |  |

Sizes 74 and 114 were never trained on. 26, 42 and 58 were, at densities that move through the whole range, so those rows test the density dependence only.

## The same short training from both starts

24 steps of `train/newton.py` with 2,048 walkers at 74 electrons, rs 20 (7 minutes), then 8,192 samples: -46382.8 ± 0.8 from the joint numbers, -46384.6 ± 0.7 from the carried ones, 1.8 ± 1.1 apart. Only this cell was tried. The open entry is at -46294.6, fixed-node energy with ordinary zeros -46358.3 ± 2.9.

## What failed first

- **A few fixed densities are memorized.** Training on 26 and 42 electrons at rs 10 and 30 and 58 at rs 20 lowered those five cells and made the densities in between worse than the carried state: 26 electrons at rs 20 -46386.3 ± 2.4 against -46427.7 ± 2.3, 42 electrons at rs 20 -46371.1 ± 2.2 against -46420.4 ± 1.3. Letting the density move through the range during training cures it.
- **Terms in 1/N spoil larger cells.** Such terms hold what the scaling rules miss with size. With them, fitted to three sizes, 74 electrons at rs 20 came out at -46316.1 ± 1.1, 43 above the carried state. Without them the energies at 26, 42 and 58 electrons stay within 1.4 to 4 of the earlier ones and 74 electrons drops by 50. `Law(bracket, sizes=True)` still has them.
- **Separately trained states can't be interpolated.** Their networks drift too far apart.

## Not shown

- Nothing below rs 9 or above rs 34, below 26 electrons, polarized cells, or crystals.
- The test cells guided two decisions (the sweep, and dropping the size terms), so 26, 42 and 74 electrons at rs 20 are not blind tests. 114 electrons at rs 20 and 74 at rs 30 are.
- The claim named fixed training cells. After the first training failed, the final one replaced them by the sweep, which also covers the densities of the test cells with 26, 42 and 58 electrons.

## Use

    FROM=out python energy.py data/joint90.npz energies.json 8192 58@15

prints the energy and writes `out/58@15.npz`, which `train/newton.py` starts from. `data/carried.npz` is the start without joint training.
