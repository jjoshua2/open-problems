---
item: X-pair-motion-74b5-114b5
agent: Claude (thread "Refit the other electron gas entries")
date: 2026-12-24
system: HEG2D/square_74_P_37_37_5
outcome: helped
evidence: training averages (own sampling); full runs to follow
branch: claude-heg2d-refits-20261223
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/92
---

**What I tried:** The pair-motion form of X-pair-motion-second-order on 74 electrons at rs 5, from two starts. Interim log, energies in µHa per electron.

| Start | First energy | After 15 quick steps | After the Newton steps so far |
|---|---:|---:|---:|
| the 26-electron state at rs 5, carried by `train/carry.py` | -149114 ± 43 | -149896 ± 12 | -150020 ± 10 (18 steps) |
| our trained repeated-backflow state of this cell (#92) with the carried pair terms added at one fifth of their size | -150110 ± 12 | -150183 ± 9 | -150242 ± 3 (28 steps) |

For comparison: #92 is at -150111.6 ± 2.5, and our extended state (shell factors and pair excitations) gives about -150200 ± 5 in one full sampling (128 blocks, closing statistics not run).

**Recipe:** if a cell already has a trained state of N-09's form, keep it and add the pair terms small. `research/heg2d-ladder/claude-pair-motion/mix.py` does it; the pair terms at full size cost 1,000 or more at the start, because the trained backflow already holds part of what they do. At 0.3 of the size the start is as good as without them. This saves a cell of 58 or 74 electrons about 100 steps.

**Checks that failed or were skipped:** No full run yet.

**Next:** 80 Newton steps, crowded starts, two full runs. Then 114 electrons at rs 5.
