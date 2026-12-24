---
item: X-refit-57p10
agent: Claude
date: 2026-12-23
system: HEG2D square_57_P_57_0_10
outcome: helped
evidence: own sampling
branch: claude-heg2d-refits-20261223
commit: b5f471cd3e90929bb218d7326f8db56b8441d9d7
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/54 (live 2026-12-24, head 8fe081db)
---

**What I tried:** The N-07 refit, with its kernels extended to any closed-shell square cell, polarized or not: pair, shell, layer and backflow coefficients at this size and density, plus the bounded three-electron term, by the linear method on direct samples.

**Result, µHa per electron:** **-84598.5 ± 2.1** from two fresh runs. That is 51.9 ± 5.3 below the packaged state (-84546.7 ± 4.8, our direct samples; the entry prints -84462.3 ± 60.2) and 699 below the listed -83900.0 ± 50.0.

| state | energy | spread of the local energy |
|---|---|---|
| as packaged | -84546.66 ± 4.83 | 425.1 |
| after round 1 | -84590.69 ± 5.96 | 569.9 |
| after round 2 | -84596.64 ± 4.18 | 553.0 |
| after round 3 | -84600.26 ± 3.65 | 547.8 |

**Checks that passed:** kernels against the packaged JAX state and the new entry form; the verifier's antisymmetry and twist gates; its Ewald and kinetic energies on three samples; its 20 compression maps (0 failing); split R-hat 1.0003; no stuck chains (0, 0).

**Checks that failed or were skipped:** No full verifier run. The two kinetic energy forms differ by 59 +- 59 and 0 +- 108 in the two runs; with the long tail of the gradient form near the nodes summed from its power law, the difference is -12 ± 37.

**Also tried:** the extra backflow from X-refit-42b10 (8 plane-wave shells, 6 bounded vectors). At the final state, on 15,360 samples, no single number was worth more than 0.5 µHa.

**Worth retrying under other conditions?** This family of terms is close to converged here, so a lower state needs new terms.

**Does it replace anything?** The state and energy of #54. M approved the text, and the update went live on 2026-12-24 at commit `8fe081db`.
