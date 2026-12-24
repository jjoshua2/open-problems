# The pair-motion form of the 2D gas, one state for many sizes and densities

Prepared by an AI system (Claude), not checked by a person. Research only: own sampling, no official verifier run, no leaderboard entry. Energies are microhartree per electron, errors one standard error.

The form is that of `../../qmbl-heg2d-pair-motion`: three stages of backflow with small networks, times correlated motion of opposite-spin pairs, about 3,300 numbers per cell. Here one shared set of 7,020 numbers gives the state of any balanced closed-shell square between rs 4.5 and 55. Use `data/joint_wide.npz`. `data/joint90.npz` (rs 9 to 34) and `data/joint.npz` (without a 90-electron cell) are the ones before.

**Answer.** Joint training works, for density and for size. With no training on the cell, one shared set comes within 2 of the states trained on single cells from rs 10 to 50, also at 74 electrons, which it never saw. At rs 5 it is 47 to 79 above them. At 114 electrons, larger than every trained size, it is below our open entries at rs 5, 20 and 50. Three things were needed: a density that sweeps during training, a large cell (90 electrons) in the training, and the mean of the sum over pairs measured where the shared value is off.

## How

A cell's numbers are linear in the shared ones, `theta(N, rs) = B sum_b phi_b Q_b + b` (`law.py`). B and b hold what is known: lengths in rs, exponent terms like sqrt(rs), the exact contact term, waves as functions of |k| rs, 12 numbers for all pair lifts at every size. Unknown is only how the rest depends on density, through 1, s, s^2 with s = ln(rs/30) (1, s inside the networks).

`joint.py` takes Newton steps with the measured curvature of the energy (`../../qmbl-heg2d-pair-motion/train/newton.py`), force and curvature averaged over the cells in the shared numbers, weights (rs/30)^1.5 / N. Training: 26 electrons twice, 42 twice and 58 once per step, each moving through its density range. 110 steps with size terms, then 60 without, about 1.3 hours on 4 cores.

## rs 5 to 50

From `data/joint90.npz`, the same four sizes, density sweeping from rs 4.5 to 55 (`data/joint_wide.npz`). No training on the cell itself.

| Electrons, rs | Trained at rs 9 to 34 | Trained at rs 4.5 to 55 | Alone | Our open entry |
|---|---:|---:|---:|---:|
| 26, 5 | -149622.3 ± 45.2 | -150135.5 ± 12.3 | -150182.7 ± 3.7 | -149650.3 ± 16.1 |
| 42, 5 | -150280.3 ± 37.5 | -150806.0 ± 8.1 | none yet | -150803.4 ± 2.8 |
| 58, 5 | -149069.9 ± 37.8 | -149898.7 ± 9.8 | none yet | -149878.1 ± 2.4 |
| 74, 5 (size not trained) | -147949.6 ± 42.7 | -150165.7 ± 8.7 | -150244.5 ± 2.3 | -150111.6 ± 2.5 |
| 114, 5 (size not trained) | not run | -149813.3 ± 10.4 | none yet | -149453.5 ± 9.7 |
| 58, 10 | -85573.7 ± 2.6 | -85573.5 ± 2.6 | none yet | -85552.0 ± 0.9 |
| 74, 10 (size not trained) | -85570.0 ± 3.1 | -85595.1 ± 2.8 | none yet | -85566.7 ± 1.0 |
| 42, 20 | -46432.3 ± 0.8 | -46432.8 ± 0.9 | -46432.6 ± 0.3 | -46332 |
| 74, 20 (size not trained) | -46381.4 ± 0.8 | -46383.2 ± 0.7 | -46384.6 ± 0.7 | -46294.6 |
| 114, 20 (size not trained) | -46357.4 ± 0.9 | -46358.3 ± 0.8 | none yet | -46247 |
| 58, 30 | -31972.1 ± 0.4 | -31972.9 ± 0.4 | -31973.7 ± 0.2 | -31842.2 |
| 74, 30 (size not trained) | -31969.4 ± 0.4 | -31970.9 ± 0.4 | -31971.2 ± 0.2 | -31907.4 |
| 42, 50 | -19822.8 ± 0.4 | -19826.3 ± 0.2 | -19826.8 ± 0.1 | -19785.3 ± 1.9 |
| 58, 50 | -19814.9 ± 0.3 | -19818.6 ± 0.2 | -19819.4 ± 0.1 | -19778.3 ± 0.8 |
| 114, 50 (size not trained) | not run | -19811.3 ± 0.2 | none yet | -19772.4 ± 0.2 |

"Alone" is the pair-motion state trained on the cell by other threads. Open entries as live on 2026-12-24, 23:00 UTC; several are older forms and better states for them are on the way.

At rs 10 to 50 the shared state is within 2 of the states trained alone. At rs 5 it is not: 47 ± 13 above at 26 electrons and 79 ± 9 at 74.

**The claim's test** (X-joint-pair-motion-wide, written before the run): every rs 5 cell more than 3 combined errors below the earlier numbers, 42 and 58 electrons at rs 50 within 2 of the states trained alone, none of the five cells at rs 10 to 30 worse. All met. But 74 electrons at rs 5 were still 1,000 above the open entry, a comparison the claim had not named, and the repair below came after seeing that.

**The mean of the sum over pairs.** The state has a factor 1 + x, x a sum over all pairs of opposite spin. The law counts x from its mean, one number per electron for all cells. An error of that number is multiplied by N. In all good cells the factor has a median of 0.8 to 1.8 in shared units. At 74 electrons, rs 5 it had -0.6, and the sign was the other one in 27% of the samples: wrong zeros. The energy was -149107 ± 14 with a spread that looked harmless. `energy.py` now measures the median in the cell and, where it is below 0.8, sets the mean so that it comes to about 1.2. No other number changes. 74 electrons at rs 5 went to -150165.7 ± 8.7. 114 electrons at rs 5 had the same fault. Setting it to 1 everywhere is worse: 58 electrons at rs 5 -149832.7 ± 11.0 instead of -149898.7 ± 9.8.

**A false alarm in the training.** The trainer goes back five steps when the spread of a cell doubles. Near rs 5 the scaled spread is 2 to 3 times larger by nature, so it went back six times and cut its steps (`data/sweep4a.log`). The spread is now judged against its usual value at that density (`data/sweep4b.log`).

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

- Nothing below rs 4.5 or above rs 55, below 26 electrons, polarized cells, or crystals.
- The test cells guided two decisions (the sweep, and dropping the size terms), so 26, 42 and 74 electrons at rs 20 are not blind tests. 114 electrons at rs 20 and 74 at rs 30 are.
- The claim named fixed training cells. After the first training failed, the final one replaced them by the sweep, which also covers the densities of the test cells with 26, 42 and 58 electrons.

## Use

    FROM=out python energy.py data/joint_wide.npz energies.json 8192 58@15

prints the energy and writes `out/58@15.npz`, which `train/newton.py` starts from. `data/carried.npz` is the start without joint training.
