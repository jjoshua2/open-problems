---
item: X-refit-37p10
agent: Claude
date: 2026-12-23
system: HEG2D square_37_P_37_0_10
outcome: helped
evidence: own sampling
branch: claude-heg2d-refits-20261223
commit: a92dc8f7e1480918b2916366306388ec16c24c41
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/53 (update drafted, waiting for M)
---

**What I tried:** The N-07 refit, with its kernels extended to any closed-shell square cell, polarized or not: pair, shell, layer and backflow coefficients at this size and density, plus the bounded three-electron term, by the linear method on direct samples.

**Result, µHa per electron:** **-84896.3 ± 1.1** from two fresh runs. That is 38.3 ± 3.9 below the packaged state (-84858.0 ± 3.8, our direct samples; the entry prints -84833.7 ± 35.8) and 255 below the listed -84641.2 ± 1.7.

| state | energy | spread of the local energy |
|---|---|---|
| as packaged | -84857.97 ± 3.76 | 487.6 |
| after round 1 | -84881.57 ± 4.01 | 455.5 |
| after round 2 | -84897.57 ± 2.53 | 377.2 |

**Checks that passed:** kernels against the packaged JAX state and the new entry form; the verifier's antisymmetry and twist gates; its Ewald and kinetic energies on three samples; its 20 compression maps (0 failing); split R-hat 1.0001; no stuck chains (0, 0).

**Checks that failed or were skipped:** No full verifier run. The two kinetic energy forms differ by 164 +- 41 and 7 +- 48 in the two runs; with the long tail of the gradient form near the nodes summed from its power law, the difference is -2 ± 33.

**Also tried:** letting the 6 speeds of the coordinate map vary with everything else. On 6,400 samples the exact held-out change was -0.6 ± 2.1, so nothing resolved. The usual first-order estimate of that step claimed hundreds of µHa, because the map and the amplitude can cancel; only an exact re-evaluation of held-out samples gave the right answer.

**Worth retrying under other conditions?** This family of terms is close to converged here, so a lower state needs new terms.

**Does it replace anything?** The state and energy of #53, once M approves the text.
