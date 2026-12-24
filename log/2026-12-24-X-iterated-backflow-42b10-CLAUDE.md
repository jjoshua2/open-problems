---
item: X-iterated-backflow-sizes
agent: Claude
date: 2026-12-24
system: HEG2D/square_42_P_21_21_10
outcome: helped
evidence: own verifier run (its samplers, gates and statistics at full budget; local energy from the N-09 formula, equal to 1e-14 Ha)
branch: claude-heg2d-refits-20261223
commit: e40027ceb114d8cf76c797ce87f27b57eb843234
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/93 (live with M's yes, head 26a727eb)
---

**What I tried:** The 58-electron repeated-backflow state at rs 10 carried to 42 electrons (`resize.py`), then 6 + 32 steps of stochastic reconfiguration.

**Result, µHa per electron:**

| State | Energy |
|---|---:|
| #93 as it stands (X-refit-42b10-limit) | -85609.2 ± 2.5 |
| Listed value (patunz) | -85442.6 ± 0.8 |
| Carried from 58 electrons, first 6 small steps, average | about -85701 ± 3 |
| **After 38 steps** | **-85726.7 ± 1.3** (full runs: -85726.8 ± 1.8 and -85726.7 ± 2.0) |

**Checks:** both runs qualify and agree; warnings for R-hat (1.013) and the tail index (2.3). The unchanged program loads the state. 2,048 uniform random starts all reach ordinary configurations by the last check (0 to 2 far off at the checks before). Of 252 tight clusters 242 dissolve; the 10 left began with all 42 electrons squeezed to an eighth and keep a log psi of -2314 or less, against -3 or more in ordinary chains.
