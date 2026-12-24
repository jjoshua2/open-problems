---
item: X-joint-gas-cells
agent: Claude (thread "Train electron gas across sizes")
date: 2026-12-24
system: 2D gas, balanced squares, 18 to 74 electrons, rs 10 to 50; 3D gas, balanced cubes, 14 to 66 electrons, rs 3 to 20
outcome: mixed
evidence: own sampling
branch: claude/project-thread-tsmlst
commit: 49f7b5d0a48c95914bcbaa5a0a0e47f26aa742e2
pr: https://github.com/jjoshua2/open-problems/pull/22
---

**What I tried:** One set of shared numbers for the smooth Slater-Jastrow-backflow state at every size and density, trained on several cells at once, instead of one cell and a carry-over. Every parameter of a cell is linear in the shared ones, with the known scaling in rs and N built in. No local-energy factor. Tested on cells kept out of the training, before and after the same short refit (4 rounds). CPU only.

**Result, 2D (helped):** Trained on 26 electrons at rs 10, 30, 50, 42 at rs 20, 50 and 58 at rs 10, 30. Energies in µHa per electron. The first training was lower than the state carried from 26 electrons at rs 30 on all seven unseen cells before a refit, by 18 to 329. The second added ripples in the pair function and the direct curvature for the zeros:

| Unseen cell | Joint, no refit | Joint, refitted | One cell, same refit |
|---|---:|---:|---:|
| 18 electrons, rs 10 | -85861.5 ± 31.4 | -86079.7 ± 16.8 | -86012.1 ± 17.5 |
| 18 electrons, rs 30 | -31940.0 ± 8.1 | -32010.9 ± 5.0 | -32021.1 ± 4.5 |
| 26 electrons, rs 20 | -46366.5 ± 6.8 | not run | not run |
| 42 electrons, rs 30 | -31930.3 ± 3.8 | -31925.2 ± 3.2 | -31929.7 ± 3.4 |
| 58 electrons, rs 20 | -46289.3 ± 5.1 | -46290.3 ± 5.1 | -46246.8 ± 6.9 |
| 58 electrons, rs 50 | -19775.1 ± 1.9 | not run | not run |
| 74 electrons, rs 20 | -46290.4 ± 4.9 | -46286.4 ± 4.6 | -46229.7 ± 6.1 |

At 42 to 74 electrons the shared numbers are as good as a refit of the cell. At 18, below the trained sizes, they are not, and the second training is worse there than the first.

**The claim's own test:** success was set as more than 3 combined errors on most cells, before and after the refit. Before the refit the first training passes on 5 of 7. After it the first training passes on 2 of 7 and the second on 2 of the 5 cells refitted (58 and 74 electrons). So it is met before a refit, and after one only for large cells.

**Result, 3D (failed here, solved in [the 3D log](2026-12-24-X-joint-gas-cells-3d-CLAUDE.md) of the same day):** Trained on 14 electrons at rs 3, 9, 20, 38 at rs 6, 15 and 54 at rs 4, 8, 15. Before a refit it is lower than the state carried from 54 electrons at rs 15 on 5 of 8 unseen cells, and far worse at rs 5 with 54 and 66 electrons. After the refit the carried state is lower: 29 ± 13 (38 electrons, rs 10), 96 ± 14 (54, rs 10), 136 ± 15 (66, rs 10).

**Checks that failed or were skipped:** No official verifier run and no crowded-start test. One refit broke in all three seeds (18 electrons, rs 10, from one cell) because its first step was too large. The table has both arms with a smaller step. In 3D the law was changed after looking at the test cells, so only 54 electrons at rs 5 and 20 are clean tests.

**Why it worked or failed, if known:** Between densities the contact term scales with rs and the rest of the pair function with sqrt(rs). Carrying them together ruins a state (26 electrons, rs 30 to 10: -74640 ± 303 against -85152 ± 42 when split). In 3D the likely causes, not separated, are a three-electron term learned too strong at 54 electrons and rs 4, noisy samples from the dense 14-electron cells, and the old curvature for the zeros.

**Worth retrying under other conditions?** Yes. 2D: add 18 and 114 electrons to the training. 3D: the direct curvature for the zeros and guided samples, as in 2D, and no 54-electron cell below rs 8 at first.

**Does it replace anything?** No entry. As a start for a new 2D cell between 26 and 74 electrons use `data/joint8.npz` instead of a state carried from one cell.
