---
item: X-polarized-113-iterated
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
effort: medium
kind: refit
core_hours: 30
gain: 0.04
date: 2026-12-29
index_commit: 47d1f99c34de71538461e774ddb8b5356237aa96
system: HEG2D/square_113_P_113_0_20
method: three stages of iterated backflow with three-electron features, one determinant, carried from 69 electrons
prior: X-polarized-large-2d, X-refit-113p20-verifier-muse, X-square113-rs20-muse
baseline: #537, -46224.54 +- 0.32 uHa per electron (accelerated)
control: passed, the kernel equals the packaged state on 20 configurations
comparison: -20.3 +- 0.4 uHa per electron against #537
retry: none planned, a richer state would be a new idea
outcome: helped
evidence: accelerated
evaluator: accelerated: samplers, statistics and gates of QMBL v1.14.3 with our own compiled kernel (engine.cpp at c43c0cf5 on claude-heg2d-refits-20261223) for log psi and the local energy
artifacts: https://github.com/jjoshua2/open-problems/tree/989fe4049ab78c32f191db96df65caecdc05592f/research/heg2d-ladder/claude-iterated-polarized/square_113_P_113_0_20
branch: claude-heg2d-refits-20261223
commit: 989fe4049ab78c32f191db96df65caecdc05592f
pr: none yet (branch submit-heg2d-113-P-113-0-20-iterated-backflow-20261229, waits for the daily batch)
---

**Question and conditions.** Does the form of #443 and #446 also win on 113 electrons, all spins alike, at rs 20? Start: the trained 69-electron state at rs 20 (#443, branch claude/project-thread-bxribi), carried by scaling rules, then 15 stochastic reconfiguration steps (2,048 walkers) and 24 curvature-scaled steps (4,096 walkers), weights averaged over the last 12. Frozen before the runs. Two dimensions, zero twist, double precision, 4 CPU cores. Energies in uHa per electron.

| State and evaluator pin | Sampler, seed, burn, chains | Requested / completed | Estimate ± SE | Gates and warnings |
|---|---|---|---|---|
| params.npz 5cae17f8, QMBL v1.14.3 code with our kernel | first (all electrons), 7511, 2,260 moves, 128 | 65,536 / 65,536 | -46244.69 ± 0.20 | qualified; warnings: thermalisation (MSER suggests a cut of 12.7%, z -0.30), tail index 2.9, 3 chains with higher weight |
| same | second (one electron), 7512, 255,380 moves, 128 | 65,536 / 65,536 | -46244.90 ± 0.21 | qualified; warnings: R-hat 1.010, tail index 2.4, 4 chains with higher weight |

Mean -46244.79 ± 0.14, 0.7 standard errors apart, 215 below the listed value.

**Kernel check:** `compare-evaluators` of research-stable 2.7.1 on 16 recorded samples of the runs and 4 squeezed clusters: log|psi| within 1e-11, every sign, kinetic energy within 3.4e-11 Ha.

**Crowded starts:** 2,048 uniform starts reach ordinary configurations. 46 of 252 clusters (17 or more electrons at 0.4 or less) stay packed at log|psi| -1275 or less against -797 or more, so they carry no weight.

**Decision.** Kept for the daily batch. The unchanged scorer was not run. rs 30 is in its second run and rs 40 in its first (claim X-polarized-113-iterated).
