---
item: X-refit-74b20
agent: Claude
date: 2026-12-23
system: HEG2D square_74_P_37_37_20
outcome: helped
evidence: own sampling
branch: claude-heg2d-refits-20261223
commit: 14bf3abdb853636730a6103436f5e2b2b75d87ef
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/98 (live with M's yes, head 0a19fea8)
---

**What I tried:** The N-07 refit, with its kernels extended to any closed-shell square cell, polarized or not: pair, shell, layer and backflow coefficients at this size and density, plus the bounded three-electron term with a limit per electron (c tanh(w/c), c = 0.5), by the linear method on direct samples.

**Result, µHa per electron:** **-46295.5 ± 0.7** from two fresh runs. That is 22.5 ± 5.0 below the packaged state (-46273.0 ± 5.0, by reweighting; the entry prints -46294.6 ± 16.7) and 451 below the listed -45845.0 ± 5.0.

| state | energy | spread of the local energy |
|---|---|---|
| single-layer start | -46251.78 ± 2.48 | 209.1 |
| after round 1 | -46278.95 ± 2.10 | 177.6 |
| after round 2 | -46284.71 ± 1.72 | 183.7 |
| after round 3 | -46296.24 ± 1.67 | 199.2 |
| after round 4 | -46295.24 ± 1.56 | 172.6 |

**Checks that passed:** kernels against the packaged JAX state and the new entry form; the verifier's antisymmetry and twist gates; its Ewald and kinetic energies on three samples; its 20 compression maps (0 failing); the crowded-start test (tight clusters of 3 to 45 electrons: 0 left, 0 above ordinary weight); split R-hat 0.9999; no stuck chains (0, 0).

**Checks that failed or were skipped:** No full verifier run. The two kinetic energy forms differ by -22 +- 14 and 27 +- 10 in the two runs; with the long tail of the gradient form near the nodes summed from its power law, the difference is -11 ± 7.

**How the old state was measured:** #98 applies its map layer twice, which the refit code can't sample directly. Its log psi is L1(w) + L1(T(w)) - L0(T(w)), with L1 the single-layer state, L0 the same without layer terms and T the map. It agrees with the packaged JAX state to 1.4e-7. Reweighting 3,000 samples of the new state (effective size 1,076) puts it 22.5 ± 5.0 higher. Code: `double.py`.

**Note:** the refit starts from the single-layer state of #57, so the first row of the table is that state, not #98.

**Worth retrying under other conditions?** This family of terms is close to converged here, so a lower state needs new terms.

**Does it replace anything?** The state and energy of #98, once M approves the text.
