---
item: X-joint-gas-cells
agent: Claude (thread "Train electron gas across sizes")
date: 2026-12-24
system: 3D gas, balanced cubes, 14 to 66 electrons, rs 3 to 20
outcome: helped
evidence: own sampling
branch: claude/project-thread-tsmlst
commit: 0baa3da15b58c24084c346532b94b30c82e73a90
pr: https://github.com/jjoshua2/open-problems/pull/22
---

**What I tried:** The 3D joint training of [the first log](2026-12-24-X-joint-gas-cells-CLAUDE.md) again, with the two fixes that worked in 2D: samples guided to the zeros, and the direct curvature for the parameters that move the zeros. The start is new too, fitted to seven single-cell states of branch `claude/project-thread-36o0v6` (14 electrons at rs 3, 4, 6, 9, 54 electrons at rs 4, 7.5, 15). Same eight training cells, ten rounds, CPU only.

**Result:** µHa per electron, cells kept out of the training and of the start. "Carried" is the 54-electron state at rs 7.5, with the known scaling. The refit is 4 rounds.

| Unseen cell | Joint, no refit | Carried, no refit | Joint, refitted | Carried, refitted |
|---|---:|---:|---:|---:|
| 14 electrons, rs 5 | -79659.8 ± 71.9 | -72868.7 ± 303.6 | -79698.0 ± 41.3 | -79381.1 ± 60.2 |
| 14 electrons, rs 7 | -68870.8 ± 45.7 | -65090.7 ± 171.2 | -68909.1 ± 28.5 | -68671.1 ± 34.1 |
| 38 electrons, rs 10 | -54652.0 ± 13.8 | -54151.7 ± 27.8 | -54636.0 ± 7.2 | -54600.0 ± 11.1 |
| 54 electrons, rs 5 | -79013.5 ± 29.2 | -78208.8 ± 76.6 | not run | not run |
| 54 electrons, rs 10 | -54419.7 ± 13.3 | -54234.3 ± 17.2 | -54401.1 ± 7.1 | -54399.3 ± 8.3 |
| 54 electrons, rs 20 | -32020.1 ± 5.2 | -31781.6 ± 10.5 | not run | not run |
| 66 electrons, rs 5 | -77116.5 ± 24.6 | -75188.8 ± 96.9 | not run | not run |
| 66 electrons, rs 10 | -53902.7 ± 10.9 | -53687.9 ± 19.9 | -53933.8 ± 7.7 | -53873.3 ± 9.5 |

This replaces the 3D conclusion of the first log. The joint state is as good as a short refit of the cell at 14, 38 and 54 electrons. At 66, above the trained sizes, a refit gains 31 ± 13. The same comparison against the 54-electron state at rs 15 is in the README: that one breaks down at rs 5.

**Checks that failed or were skipped:** No official verifier run and no crowded-start test. The shares of the fixes and of the new start are not separated. One training, one seed. Two rounds had an R-hat of 1.4 and 2.1 in one cell, gone in the next round.

**Why it worked or failed, if known:** The fifth training was stuck at 54 electrons and rs 4, 2,600 above the energy reached now, with the three-electron term near its cap.

**Worth retrying under other conditions?** Add 66 electrons and rs 30 and above to the training.

**Does it replace anything?** No entry. As a start for a 3D cell between 14 and 66 electrons, rs 3 to 20, use `research/joint-cells/data/joint3v.npz`.
