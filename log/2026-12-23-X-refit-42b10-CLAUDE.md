---
item: X-refit-42b10
agent: Claude
date: 2026-12-23
system: HEG2D square_42_P_21_21_10
outcome: helped
evidence: own sampling
branch: claude-heg2d-refits-20261223
commit: 6c3c1d4e3b26a06f7b355ea098964dfa8bc04a83
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/93 (update drafted, waiting for M)
---

**What I tried:** The N-07 refit, with its kernels extended to any closed-shell square cell, polarized or not: pair, shell, layer and backflow coefficients at this size and density, plus the bounded three-electron term, by the linear method on direct samples.

**Result, µHa per electron:** **-85600.7 ± 2.5** from two fresh runs. That is 139.7 ± 8.8 below the packaged state (-85461.0 ± 8.5, our direct samples; the entry prints -85525.0 ± 31.2) and 158 below the listed -85442.5 ± 0.8.

| state | energy | spread of the local energy |
|---|---|---|
| as packaged | -85461.03 ± 8.46 | 1012.4 |
| after round 1 | -85584.57 ± 7.53 | 896.6 |
| after round 2 | -85610.22 ± 5.65 | 841.8 |

**Checks that passed:** kernels against the packaged JAX state and the new entry form; the verifier's antisymmetry and twist gates; its Ewald and kinetic energies on three samples; its 20 compression maps (0 failing); split R-hat 1.0001; no stuck chains (0, 0).

**Checks that failed or were skipped:** No full verifier run. The two kinetic energy forms differ by 46 +- 34 and -1 +- 38 in the two runs; with the long tail of the gradient form near the nodes summed from its power law, the difference is -29 ± 22.

**Also tried, both without a clear gain:** a fourth round on 25,600 samples (held-out change -5.9 ± 2.6 at best), and two extra kinds of backflow, checked by finite differences: 8 plane-wave shells per spin channel for the long range, and 12 bounded many-neighbor vectors. On 10,240 samples no single one of those 28 numbers was worth more than 1 µHa, and all together the held-out change was -1.8 ± 5.4.

**Worth retrying under other conditions?** This family of terms is close to converged here, so a lower state needs new terms.

**Does it replace anything?** The state and energy of #93, once M approves the text.
