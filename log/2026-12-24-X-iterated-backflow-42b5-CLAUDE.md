---
item: X-iterated-backflow-sizes
agent: Claude
date: 2026-12-24
system: HEG2D/square_42_P_21_21_5
outcome: helped
evidence: own verifier run (its samplers, gates and statistics at full budget; local energy from the N-09 formula, equal to 1e-14 Ha)
branch: claude-heg2d-refits-20261223
commit: 35aedf093661328ff4ff2374d6494eff0eb877f4
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/142 (live with M's yes, head b0271ffd)
---

**What I tried:** The N-09 state carried from 58 to 42 electrons at rs 5 (`resize.py`), then 6 + 32 steps of stochastic reconfiguration.

**Result, µHa per electron:**

| State | Energy |
|---|---:|
| #142 as it stands | -150164.4 ± 45.4 |
| Listed value (patunz) | -149635.0 ± 3.9 |
| Carried from 58 electrons, first 6 small steps, average | about -150680 ± 8 |
| **After 38 steps** | **-150710.6 ± 3.5** (full runs: -150711.3 ± 4.9 and -150709.9 ± 4.9) |

**Checks:** both runs qualify and agree; warnings for R-hat (1.011) and the tail index (2.4). The unchanged program loads the state. 2,048 uniform random starts all reach ordinary configurations. All 252 tight clusters dissolve, the fully packed ones too.

**Together with 74 electrons:** the state carries at fixed density in both directions, smaller and larger. Training after the copy adds 25 to 30.
