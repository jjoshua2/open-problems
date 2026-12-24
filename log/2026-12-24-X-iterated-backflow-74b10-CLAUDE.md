---
item: X-iterated-backflow-sizes
agent: Claude
date: 2026-12-24
system: HEG2D/square_74_P_37_37_10
outcome: helped
evidence: own verifier run (its samplers, gates and statistics at full budget; local energy from the N-09 formula, equal to 1e-14 Ha)
branch: claude-heg2d-refits-20261223
commit: e9cc917b529fa90fde12f7394b66e1d87b89f079
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/55 (update drafted, waiting for M)
---

**What I tried:** The 58-electron repeated-backflow state at rs 10 carried to 74 electrons (`resize.py`), then 6 + 20 steps of stochastic reconfiguration.

**Result, µHa per electron:**

| State | Energy |
|---|---:|
| #55 as it stands (Muse's refit, X-refit-74b10) | -85434.1 ± 7.5 |
| Listed value (Tanatar and Ceperley 1989) | -84290 ± 20 |
| Carried from 58 electrons, first 6 small steps, average | about -85546 ± 2 |
| **After 26 steps** | **-85566.7 ± 1.0** (full runs: -85564.9 ± 1.4 and -85568.3 ± 1.3) |

**Checks:** both runs qualify; they differ by 1.7 standard errors. Warnings for R-hat (1.013), the tail index (2.4) and, in run 1, two chains in a group of higher weight. The unchanged program loads the state. 2,048 uniform random starts all reach ordinary configurations. Of 252 tight clusters 238 dissolve; the 14 left began with 45 or 74 electrons squeezed to an eighth and keep a log psi of -2595 or less, against 28 or more in ordinary chains.

**Speed:** set `OPENBLAS_NUM_THREADS=1` for this trainer. Four BLAS threads in each of four JAX workers made the local energy 2.5 times slower.
