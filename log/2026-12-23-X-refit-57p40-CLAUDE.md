---
item: X-refit-57p40
agent: Claude
date: 2026-12-23
system: HEG2D square_57_P_57_0_40
outcome: helped
evidence: own sampling
branch: claude-heg2d-refits-20261223
commit: fea699b7f28aa658ae493461d02fa07c48c1d61e
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/115 (live with M's yes, head 10592298)
---

**What I tried:** The N-07 refit, with its kernels extended to any closed-shell square cell, polarized or not: pair, shell, layer and backflow coefficients at this size and density, plus the bounded three-electron term with a limit per electron (c tanh(w/c), c = 0.5), by the linear method on direct samples.

**Result, µHa per electron:** **-24426.2 ± 0.2** from two fresh runs. That is 23.9 ± 0.8 below the packaged state (-24402.3 ± 0.7, our direct samples; the entry prints -24417.3 ± 9.0) and 66 below the listed -24360.0 ± 5.0.

| state | energy | spread of the local energy |
|---|---|---|
| as packaged | -24402.31 ± 0.72 | 63.5 |
| after round 1 | -24421.43 ± 0.54 | 47.9 |
| after round 2 | -24423.11 ± 0.45 | 65.9 |
| after round 3 | -24390.87 ± 2.34 | 285.3 |
| after round 4 | -24426.35 ± 0.40 | 66.2 |

**Checks that passed:** kernels against the packaged JAX state and the new entry form; the verifier's antisymmetry and twist gates; its Ewald and kinetic energies on three samples; its 20 compression maps (0 failing); the crowded-start test (tight clusters of 3 to 45 electrons: 0 left, 0 above ordinary weight); split R-hat 1.0004; no stuck chains (0, 0).

**Checks that failed or were skipped:** No full verifier run. The two kinetic energy forms differ by -3 +- 4 and 2 +- 3 in the two runs; with the long tail of the gradient form near the nodes summed from its power law, the difference is -4 ± 2.

**Second fitting path:** one step on the first path overshot (the round 3 state sampled at -24390.9), so a second path started from the round 1 state with a higher floor on the effective sample size. After two rounds it reached -24426.7 ± 0.4, the same energy, so the first result stands.

**Worth retrying under other conditions?** This family of terms is close to converged here, so a lower state needs new terms.

**Does it replace anything?** The state and energy of #115, once M approves the text.
