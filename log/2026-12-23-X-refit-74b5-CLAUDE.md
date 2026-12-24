---
item: X-refit-74b5
agent: Claude
date: 2026-12-23
system: HEG2D square_74_P_37_37_5
outcome: helped
evidence: own sampling
branch: claude-heg2d-refits-20261223
commit: d353ae15d2f29dee85194f058bef72408446724d
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/92 (never published: X-iterated-backflow-74b5 replaced it first)
---

**What I tried:** The N-07 refit, with its kernels extended to any closed-shell square cell, polarized or not: pair, shell, layer and backflow coefficients at this size and density, plus the bounded three-electron term with a limit per electron (c tanh(w/c), c = 0.5), by the linear method on direct samples.

**Result, µHa per electron:** **-149824.5 ± 7.9** from two fresh runs. That is 744.5 ± 36.8 below the packaged state (-149079.9 ± 35.9, our direct samples; the entry prints -149181.5 ± 101.2) and 2474 below the listed -147350.0 ± 50.0.

| state | energy | spread of the local energy |
|---|---|---|
| as packaged | -149079.93 ± 35.91 | 2997.3 |
| after round 1 | -149485.33 ± 34.69 | 2987.3 |
| after round 2 | -149383.25 ± 31.33 | 3479.7 |
| after round 3 | -149749.76 ± 26.06 | 2604.6 |
| after round 4 | -149803.62 ± 23.15 | 2491.0 |
| after round 5 | -149749.01 ± 23.35 | 2576.6 |
| after round 6 | -149765.24 ± 22.40 | 2340.6 |
| after round 7 | -149797.09 ± 12.15 | 2250.5 |
| after round 8 | -149843.13 ± 12.48 | 2255.9 |

**Checks that passed:** kernels against the packaged JAX state and the new entry form; the verifier's antisymmetry and twist gates; its Ewald and kinetic energies on three samples; its 20 compression maps (0 failing); the crowded-start test (tight clusters of 3 to 45 electrons: 0 left, 0 above ordinary weight); split R-hat 1.0002; no stuck chains (0, 0).

**Checks that failed or were skipped:** No full verifier run. The two kinetic energy forms differ by 74 +- 139 and 52 +- 226 in the two runs; with the long tail of the gradient form near the nodes summed from its power law, the difference is -36 ± 78.

**Note:** a first pair of final runs, after round 7, gave -149816.0 ± 8.8. Round 7 still predicted a clear gain, so two rounds of 40,960 samples followed, and the numbers above come from new runs of the last state. The energies agree within the errors, so rounds 8 and 9 added about 10 at most.

**Worth retrying under other conditions?** This family of terms is close to converged here, so a lower state needs new terms.

**Does it replace anything?** The state and energy of #92, once M approves the text.
