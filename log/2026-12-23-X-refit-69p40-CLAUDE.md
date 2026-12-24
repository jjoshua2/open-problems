---
item: X-refit-69p40
agent: Claude
date: 2026-12-23
system: HEG2D square_69_P_69_0_40
outcome: helped
evidence: own sampling
branch: claude-heg2d-refits-20261223
commit: 78cefc1486883c77286fc2815cf30513f53aaa41
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/151 (live with M's yes, head b5bf56c6)
---

**What I tried:** The N-07 refit, with its kernels extended to any closed-shell square cell, polarized or not: pair, shell, layer and backflow coefficients at this size and density, plus the bounded three-electron term with a limit per electron (c tanh(w/c), c = 0.5), by the linear method on direct samples.

**Result, µHa per electron:** **-24432.5 ± 0.2** from two fresh runs. That is 22.7 ± 0.9 below the packaged state (-24409.8 ± 0.8, our direct samples; the entry prints -24409.2 ± 6.5) and 57 below the listed -24375.5 ± 2.0.

| state | energy | spread of the local energy |
|---|---|---|
| as packaged | -24409.78 ± 0.84 | 55.9 |
| after round 1 | -24418.19 ± 0.81 | 65.2 |
| after round 2 | -24432.03 ± 0.42 | 45.0 |
| after round 3 | -24431.98 ± 0.44 | 44.8 |
| after round 4 | -24432.78 ± 0.39 | 42.7 |

**Checks that passed:** kernels against the packaged JAX state and the new entry form; the verifier's antisymmetry and twist gates; its Ewald and kinetic energies on three samples; its 20 compression maps (0 failing); the crowded-start test (tight clusters of 3 to 45 electrons: 0 left, 0 above ordinary weight); split R-hat 1.0007; no stuck chains (0, 0).

**Checks that failed or were skipped:** No full verifier run. The two kinetic energy forms differ by 2 +- 4 and 1 +- 4 in the two runs; with the long tail of the gradient form near the nodes summed from its power law, the difference is -2 ± 2.

**Worth retrying under other conditions?** This family of terms is close to converged here, so a lower state needs new terms.

**Does it replace anything?** The state and energy of #151, once M approves the text.
