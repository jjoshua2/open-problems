---
item: X-joint-pair-motion-sizes
agent: Claude (thread "Train electron gas across sizes")
date: 2026-12-24
system: 2D gas, balanced squares, 26 to 114 electrons, rs 10 to 30
outcome: helped
evidence: own sampling
branch: claude/project-thread-tsmlst
commit: 71872df1bd2be2939c3acd64f43de1d78945358b
pr: https://github.com/jjoshua2/open-problems/pull/22
---

**What I tried:** The shared pair-motion numbers of [X-joint-pair-motion](2026-12-24-X-joint-pair-motion-CLAUDE.md) again, with 90 electrons added to 26, 42 and 58, each density sweeping from rs 9 to 34. 60 steps, 42 minutes on 4 cores.

**Result:** µHa per electron, no training on the cell itself. "Alone" is the state trained for that cell.

| Electrons, rs | Before (26 to 58) | With 90 | Change | Alone |
|---|---:|---:|---:|---:|
| 74, 20 (size not trained) | -46366.2 ± 1.0 | -46381.4 ± 0.8 | -15.2 ± 1.3 | -46384.6 ± 0.7 (24 steps only) |
| 74, 30 (size not trained) | -31962.6 ± 0.5 | -31969.4 ± 0.4 | -6.8 ± 0.6 | -31971.2 ± 0.2 |
| 114, 20 (size not trained) | -46343.0 ± 1.1 | -46357.4 ± 0.9 | -14.4 ± 1.4 | none yet |
| 26, 20 | -46454.6 ± 1.1 | -46452.6 ± 1.2 | 2.0 ± 1.6 | -46454.9 ± 0.5 |
| 42, 20 | -46432.0 ± 0.8 | -46432.3 ± 0.8 | -0.3 ± 1.1 | -46432.6 ± 0.3 |
| 58, 10 | -85579.3 ± 2.2 | -85573.7 ± 2.6 | 5.6 ± 3.4 | none yet |
| 58, 30 | -31971.9 ± 0.4 | -31972.1 ± 0.4 | -0.2 ± 0.6 | -31973.7 ± 0.2 |

Also 74 electrons at rs 10: -85570.0 ± 3.1, the older shared numbers were not measured there.

**The claim's own test:** met. 114 electrons and both 74-electron cells are lower by more than 10 combined errors, and 26 and 42 electrons at rs 20 did not rise by 3.

**Why it worked:** No scaling rule was wrong: what 74 electrons lacked was spread over pair functions, waves and backflow. The small cells alone did not fix the numbers that matter in large ones. The 60 steps before this run, without a large cell, did not lower 74 electrons, so it is not the extra training.

**Checks that failed or were skipped:** No official verifier run. 58 electrons at rs 10 came out 5.6 ± 3.4 higher.

**Worth retrying under other conditions?** Yes: densities below rs 9 and above 34, polarized cells.

**Does it replace anything?** No entry. Starts for 74 electrons at rs 10 and 114 at rs 20 went to the threads that hold those cells.
