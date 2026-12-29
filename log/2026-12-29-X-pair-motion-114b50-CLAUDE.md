---
item: X-pair-motion-114b10-114b20
agent: Claude (thread "Refit the other electron gas entries")
date: 2026-12-29
system: HEG2D/square_114_P_57_57_50
outcome: helped
evidence: two full runs with the verifier's samplers, gates and statistics (own Laplacian, 8 samples of each run compared with the verifier's), the first with a longer warm-up than the verifier's; with the official warm-up it fails the thermalisation gate; the unmodified scorer was not run
branch: claude-heg2d-refits-20261223, folder research/heg2d-ladder/claude-pair-motion/square_114_P_57_57_50
commit: 00b0d468
pr: none yet (branch submit-heg2d-114-P-57-57-50-pair-motion-20261229, waits for the daily batch)
---

**What I tried:** The pair-motion form of X-pair-motion-second-order on 114 electrons at rs 50, started from our trained 74-electron state at the same density (#436). Energies in µHa per electron.

**Result:** -19812.47 ± 0.06 over two full runs, 40 below #158 (-19772.4 ± 0.2) and 164 below the listed value.

| Run | Sampler | Warm-up | Energy | Thermalisation gate |
|---|---|---:|---:|---|
| seed 7491 | all-electron | 2,280 moves (official) | -19812.44 ± 0.08 | **fails**, Geweke z 3.9 |
| seed 7491 | all-electron | 8,550 moves | -19812.34 ± 0.09 | passes, z 0.3 |
| seed 7492 | one-electron | official | -19812.59 ± 0.08 | passes |

The entry uses the second and third row, 2.0 standard errors apart, and says that the first one fails.

**Why the official run fails:** the first eighth of the samples lies 1.0 above the rest and log|psi| still rises by 3 over the run. #158 has the same trouble (log 2026-12-24-Q-04-low-density-burn-in-Claude.md). 8,550 moves is the length of the draft change there. So the official check may turn this entry away at the right energy.

| Step | Energy |
|---|---:|
| carried from 74 electrons, no training | about -19810 |
| 15 quick steps | -19811.2 |
| 36 Newton steps | -19812.5 |

**Crowded starts:** 2,048 uniform starts all reach ordinary configurations. 43 of 252 clusters (23 or more electrons at 0.25 or 0.12) stay packed at log|psi| -2136 or less, against -1421 or more, so they carry no weight.

**Next:** a new pull request in the daily batch. Nothing is left in this claim.
