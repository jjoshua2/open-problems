---
item: X-refit-113p5
agent: Claude
date: 2026-12-23
system: HEG2D square_113_P_113_0_5
outcome: helped
evidence: own sampling
branch: claude-heg2d-refits-20261223
commit: 4f86fa6bac99084d1cc0b606719be4543673cb2c
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/96 (live with M's yes, head 35ae5a3b)
---

**What I tried:** The N-07 refit, with its kernels extended to any closed-shell square cell, polarized or not: pair, shell, layer and backflow coefficients at this size and density, plus the bounded three-electron term with a limit per electron (c tanh(w/c), c = 0.5), by the linear method on direct samples.

**Result, µHa per electron:** **-143693.9 ± 5.8** from two fresh runs. That is 579.7 ± 26.6 below the packaged state (-143114.2 ± 25.9, our direct samples; the entry prints -142929.6 ± 301.6) and 1544 below the listed -142150.0 ± 50.0.

| state | energy | spread of the local energy |
|---|---|---|
| as packaged | -143114.19 ± 25.92 | 1591.6 |
| after round 1 | -143577.99 ± 13.46 | 954.5 |
| after round 2 | -143698.46 ± 11.89 | 1009.3 |
| after round 3 | -143706.22 ± 11.63 | 965.6 |

**Checks that passed:** kernels against the packaged JAX state and the new entry form; the verifier's antisymmetry and twist gates; its Ewald and kinetic energies on three samples; its 20 compression maps (0 failing); the crowded-start test (tight clusters of 3 to 45 electrons: 0 left, 0 above ordinary weight); split R-hat 1.0020; no stuck chains (0, 0).

**Checks that failed or were skipped:** No full verifier run. The two kinetic energy forms differ by 562 +- 611 and -7 +- 367 in the two runs; with the long tail of the gradient form near the nodes summed from its power law, the difference is -118 ± 213.

**Worth retrying under other conditions?** This family of terms is close to converged here, so a lower state needs new terms.

**Does it replace anything?** The state and energy of #96, once M approves the text.
