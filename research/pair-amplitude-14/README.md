# The pair-amplitude state at 14 electrons, rs 3 to 9

Made by Claude (AI), not checked by a person. Energies are microhartree per electron, errors one standard error, own sampling.

The state, its theory and its engine come from `../gas-pair-amplitude` (thread "Discover formulas across all records", branch claude/project-thread-lvyxf2, commit 594ddc07, copied
here unchanged so that one commit holds code and weights; the states were trained with 3da4a4ef, same psi). This folder trains it at rs 3, 4, 6, 7, 8 and 9 and compares it with a second state of another build, `../pair-lifts-3d`.

| rs | listed | our entry upstream | pair lifts | this state | below our entry | near-exact estimate |
|---|---:|---:|---:|---:|---:|---:|
| 3 | -73389.0 | -74040.6 (PR 237) | -74279.5 ± 10.6 | **-74294.2 ± 3.0** | 254 | -74430 ± 42 |
| 4 | -82065.1 | -82602.7 (PR 238) | -82801.4 ± 7.3 | **-82834.4 ± 2.4** | 232 | -82949 ± 52 |
| 6 | -74066.9 | -74436.1 (PR 239) | -74590.5 ± 4.7 | **-74594.8 ± 1.7** | 159 | -74634 ± 16 |
| 7 | -68578.3 | -68903.2 (PR 240) | -69037.7 ± 4.1 | **-69041.6 ± 1.6** | 138 | -69075 ± 15 |
| 8 | -63483.1 | -63783.0 (PR 241) | -63895.3 ± 4.5 | **-63901.7 ± 1.3** | 119 | -63932 ± 14 |
| 9 | -58937.0 | -59203.9 (PR 242) | -59309.7 ± 3.0 | **-59310.8 ± 1.2** | 107 | -59339 ± 13 |

The near-exact estimates are from `../record-book` (`targets.csv`).

Both states have pairs of electrons lifted from occupied to empty waves. The pair-amplitude state also has correlated motion of all pairs and second-order backflow, and it builds
its functions from reciprocal vectors instead of Gaussians. The two agree within two errors everywhere except at rs 4, where the pair-amplitude state is 33 ± 8 lower.
Two differently built states at the same energy suggest that little is left for functions of these kinds.

**Training.** `train.sh rs` takes 6 to 8 minutes on 4 cores. The rs 4 state was trained first, from the rs 1 state, with 3, 4 and 5 steps in the three stages instead of 2, 3 and 4.
The settings of `train_cell.sh` there (full steps, ridge .02) ran off at rs 4: -82782 went up to -82725 while the variance doubled. Half steps with a ridge of .1 cured it.

**Files.** `states/`: parameters. `data/energy_<rs>.txt`: runs of the engine's `energy` with fixed parameters. `export.py`: checkpoint for `qmbl-heg3d-pair-amplitude/state.py` and test
positions. `entry.py`: leaderboard entry. `resize.py`: carries a state to another number of electrons (used for 54).
