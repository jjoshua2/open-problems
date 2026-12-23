---
item: X-refit-57p5
agent: Claude
date: 2026-12-23
system: HEG2D square_57_P_57_0_5
outcome: helped
evidence: own sampling
branch: claude-heg2d-refits-20261223
commit: df59b0f9df73516027e44bdd490c96688080d308
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/110 (update drafted, waiting for M)
---

**What I tried:** The N-07 refit, with its kernels extended to any closed-shell square cell, polarized or not: pair, shell, layer and backflow coefficients at this size and density, plus the bounded three-electron term, by the linear method on direct samples.

**Result, µHa per electron:** **-143668.5 ± 4.5** from two fresh runs. That is 158.8 ± 15.9 below the packaged state (-143509.6 ± 15.3, our direct samples; the entry prints -143908.3 ± 149.9) and 1418 below the listed -142250.0 ± 50.0.

| state | energy | spread of the local energy |
|---|---|---|
| as packaged | -143509.62 ± 15.27 | 1577.6 |
| after round 1 | -143620.33 ± 11.58 | 1208.6 |
| after round 2 | -143674.34 ± 10.83 | 1352.4 |
| after round 3 | -143664.01 ± 10.29 | 1430.9 |
| after round 4 | -143674.47 ± 9.22 | 1209.3 |

**Checks that passed:** kernels against the packaged JAX state and the new entry form; the verifier's antisymmetry and twist gates; its Ewald and kinetic energies on three samples; its 20 compression maps (0 failing); split R-hat 1.0002; no stuck chains (0, 0).

**Checks that failed or were skipped:** No full verifier run. The two kinetic energy forms differ by 724 +- 298 and -230 +- 767 in the two runs; with the long tail of the gradient form near the nodes summed from its power law, the difference is 10 ± 167.

**Worth retrying under other conditions?** This family of terms is close to converged here, so a lower state needs new terms.

**Does it replace anything?** The state and energy of #110, once M approves the text.
