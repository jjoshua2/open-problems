---
item: X-iterated-backflow-74b5
agent: Claude
date: 2026-12-24
system: HEG2D/square_74_P_37_37_5
outcome: helped
evidence: own verifier run (its samplers, gates and statistics at full budget; local energy from the N-09 formula, equal to 1e-14 Ha)
branch: claude-heg2d-refits-20261223
commit: 74e28cba0373db201abbe9be54cc9a3f231e5788
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/92 (live with M's yes, head da74605b)
---

**What I tried:** The N-09 state (three stages of backflow with a small three-electron layer) carried from 58 to 74 electrons at the same density, then a short training. Each radial function is refitted as the same function of r / rs in the new cell (11 Gaussians instead of 10, longer cutoff), and the plane-wave terms are read off as functions of the wave number. Everything else is copied. Code: `resize.py`.

**Result, µHa per electron:**

| State | Energy | Kind of number |
|---|---:|---|
| Printed in #92 | -149181.5 ± 101.3 | own sampling |
| Our refit of that state (X-refit-74b5) | -149824.5 ± 7.9 | own sampling |
| Carried from 58 electrons, first 14 small steps, average | about -150085 ± 4 | training steps |
| **After 46 steps in all** | **-150111.6 ± 2.5** | two full runs, one per sampler: -150112.2 ± 3.5 and -150111.0 ± 3.7 |

**Size carries almost for free at fixed density.** The copied weights were already 260 below the refit of the older state, and training added only about 25.

**Checks that passed:** both runs qualify and agree; the unchanged program loads the state; 2,048 uniform random starts (0 or 1 far off at each check, never the same one for long); 252 tight clusters: 245 dissolved, 7 fully packed ones keep a log psi thousands below ordinary. Highest log psi 69.2 against 66.5 in ordinary chains.

**Checks that failed or were skipped:** Warnings for R-hat (1.012 and 1.013), the tail index (2.7) and, in run 1, two chains in a group of higher weight.

**Worth retrying under other conditions?** Yes: 42 and 114 electrons, and rs 10 and 20 (X-iterated-backflow-sizes, running). The verifier's Laplacian needs its pinned JAX 0.8.3; version 0.12 breaks it.

**Does it replace anything?** The state of #92 and our refit of it, once M approves the text.
