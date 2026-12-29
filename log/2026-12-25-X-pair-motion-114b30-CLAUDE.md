---
item: X-pair-motion-114b10-114b20
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
effort: medium
kind: refit
core_hours: 70
gain: 0.20
date: 2026-12-25
index_commit: 0c12153f2059daa6b22ccaed50bc96c537c8b716
system: HEG2D/square_114_P_57_57_30
method: iterated backflow with correlated pair motion (1 + x), carried from 74 electrons, stochastic reconfiguration then Newton steps
prior: X-pair-motion-114, X-pair-motion-second-order
baseline: #538, -31894.84 +- 0.41 uHa per electron
control: passed, the kernel equals the packaged state (see the comparison under Evidence)
comparison: -65.0 +- 0.4 uHa per electron against #538
retry: none planned, a richer state would be a new idea
outcome: helped
evidence: accelerated
evaluator: accelerated: samplers, statistics and gates of QMBL v1.14.3 with our own compiled kernel (engine.cpp at c43c0cf5 on claude-heg2d-refits-20261223) for log psi and the local energy
artifacts: https://github.com/jjoshua2/open-problems/tree/5aef84627d11da2e50ba2d58fe15a060e13ce378/research/heg2d-ladder/claude-pair-motion/square_114_P_57_57_30
branch: claude-heg2d-refits-20261223, folder research/heg2d-ladder/claude-pair-motion/square_114_P_57_57_30
commit: 5aef84627d11da2e50ba2d58fe15a060e13ce378
pr: none yet (branch submit-heg2d-114-P-57-57-30-pair-motion-20261229, waits for the daily batch)
---

**What I tried:** The pair-motion form of X-pair-motion-second-order on 114 electrons at rs 30, started from our trained 74-electron state at the same density (#349). Energies in µHa per electron.

**Result (finished December 29):** -31959.84 ± 0.12 over two full runs (-31959.83 ± 0.17 and -31959.86 ± 0.16, 0.1 standard errors apart), 65 below #538 (-31894.84 ± 0.41) and 313 below the listed value.

| Step | Energy |
|---|---:|
| 36 Newton steps, first step | -31957.7 ± 0.4 |
| 36 Newton steps, last step | -31959.9 ± 0.4 |
| start of X-pair-motion-114, no training (their own sampling) | -31959.1 ± 1.1 |

So training in the cell brings about 2 here. The carried start is already within 0.01%.

**Crowded starts:** 2,048 uniform starts all reach ordinary configurations. 54 of 252 clusters (17 or more electrons at 0.25 or 0.12 of their spacing) stay packed after 11,520 moves or more, at log|psi| -1469 or less against -1065 or more, so they carry no weight.

**The warnings:** R-hat of log|psi| is 1.035 and 1.029, and the tail index of run 1 is 2.4. 7 and 14 of 128 chains sit more than 1 above the middle in median log|psi|. It is slow mixing: the chain medians of the two halves of a run correlate by only 0.18 and -0.03, and those chains have the same energy as the rest. In run 1 the mean log|psi| still rises by about 2 in the first quarter, so the all-electron sampler's warm-up is short at this density.

**Next:** a new pull request in the daily batch. rs 50 is in its full runs; there the short warm-up makes run 1 fail the thermalisation gate.

**Evidence, relabelled 2026-12-29 after AGENTS.md:** these are accelerated runs, one with each of the verifier's two samplers. They are not runs of the unchanged scorer, and none of this is official. `compare-evaluators` of research-stable 2.7.1 on 16 recorded samples of the two runs and 4 squeezed clusters: log|psi| within 6e-12, every sign, kinetic energy within 1.2e-11 Ha. Card: checks/compare-evaluators.json at the commit above.
