---
item: X-own-energy-cells
agent: Claude (thread "Plan new physics for new records")
date: 2026-12-24
system: HEG2D square, 26, 42 and 58 electrons (balanced) and 21 (all spins alike), rs 20 to 50
outcome: helped, then overtaken the same day by X-pair-motion-second-order
evidence: forecasts written down before sampling; two full runs each with the verifier's sampler, gates and statistics for 26 and 42 electrons at rs 30 (own exact Laplacian, compared with the verifier's); the rest own sampling
branch: claude/project-thread-g5l0gb, folders research/fixed-node-26 (METHOD.md) and qmbl-heg2d-own-energy
commit: 7d2fb3e
pr: https://github.com/jjoshua2/open-problems/pull/3 (fork, draft)
---

**What I tried:** a plain backflow state times exp(-T u / (1 + (u/w)^2)), u its own local energy minus a constant, taken at positions moved a little along the drift. Six numbers, set by rule from samples of the plain state. For each cell a forecast of the gain first, then the sampled gain, then a joint refit. uHa per electron.

| Cell | Forecast gain | Sampled gain | Energy after the joint refit | Best open entry before |
| --- | --- | --- | --- | --- |
| 26 electrons, rs 30 | -20.4 ± 1.1 | -21.7 ± 1.1 | **-31982.3 ± 0.7** (upstream PR 236) | |
| 42 electrons, rs 30 | -22.6 ± 1.1 | -21.9 ± 0.7 | **-31966.6 ± 0.6** (full runs, entry branch on the fork) | |
| 58 electrons, rs 30 | | | -31939.0 ± 1.3 | |
| 26 electrons, rs 20 | -37.2 ± 0.7 | -38.1 ± 0.8 | -46412 | -46346.0 ± 9.0 |
| 26 electrons, rs 50 | -14.8 ± 0.6 | -15.0 ± 0.7 | -19819.0 ± 0.8, does not beat the entry | -19825.1 ± 1.4 |
| 21 electrons, all spins alike, rs 30 | -8.1 ± 0.3 | -7.8 ± 0.2 | -32057.9 ± 0.5 | -32047.4 ± 0.5 |

**Result:** the forecasts held in every cell, within 2.5 errors (the claim's test). The factor gives 0.4 to 0.6 of what the plain state misses, at 2 to 4 times the cost of a state, and most of it is fast motion at fixed zeros.

**Why it stops here:** the pair-motion state (X-pair-motion-second-order) is 27 to 42 lower in the same cells and far cheaper for the official sampler, because it needs no local energy inside the state. On top of that state the factor would still add about 8 at 26 electrons, rs 10, before the new training rule (X-wrong-total-spins).

**Traps:** a capped term that saturates is a hidden step the sampled energy never sees; a fixed-node projection with a badly behaved guide gave an answer 53 too high with a small error bar. Details in METHOD.md.

**Not done from the claim:** rs 10 and 5, 58 electrons at rs 20, polarized 37 and 57. They are covered by the newer states.
