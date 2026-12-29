---
item: X-pair-motion-114b10-114b20
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
effort: medium
kind: refit
core_hours: 70
gain: 0.20
date: 2026-12-29
index_commit: 0c12153f2059daa6b22ccaed50bc96c537c8b716
system: HEG2D/square_114_P_57_57_50
method: iterated backflow with correlated pair motion (1 + x), carried from 74 electrons, stochastic reconfiguration then Newton steps
prior: X-refit-114b50, Q-04-low-density-burn-in, X-pair-motion-114
baseline: #158, -19772.36 +- 0.20 uHa per electron
control: passed, the kernel equals the packaged state (see the comparison under Evidence)
comparison: -40.1 +- 0.2 uHa per electron against #158
retry: a pair with a verifier that chooses the warm-up from the step length, as research-stable does
outcome: helped
evidence: accelerated
evaluator: accelerated: samplers, statistics and gates of QMBL v1.14.3 with our own compiled kernel (engine.cpp at c43c0cf5 on claude-heg2d-refits-20261223) for log psi and the local energy
artifacts: https://github.com/jjoshua2/open-problems/tree/244164a88d3e9481ef3e2253494200a640b56d1a/research/heg2d-ladder/claude-pair-motion/square_114_P_57_57_50
branch: claude-heg2d-refits-20261223, folder research/heg2d-ladder/claude-pair-motion/square_114_P_57_57_50
commit: 244164a88d3e9481ef3e2253494200a640b56d1a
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

**Evidence, relabelled 2026-12-29 after AGENTS.md:** these are accelerated runs, one with each of the verifier's two samplers. They are not runs of the unchanged scorer, and none of this is official. `compare-evaluators` of research-stable 2.7.1 on 16 recorded samples of the two runs and 4 squeezed clusters: log|psi| within 1.3e-11, every sign, kinetic energy within 1.6e-12 Ha. Card: checks/compare-evaluators.json at the commit above. In this log "official warm-up" means the length QMBL v1.14.3 uses, not a run by QMBL.
