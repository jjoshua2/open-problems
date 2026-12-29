---
item: X-polarized-113-iterated
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
effort: medium
kind: refit
core_hours: 30
gain: 0.24
date: 2026-12-29
index_commit: 47d1f99c34de71538461e774ddb8b5356237aa96
system: HEG2D/square_113_P_113_0_30
method: three stages of iterated backflow with three-electron features, one determinant, carried from 69 electrons
prior: X-polarized-large-2d, the rs 20 log of this claim
baseline: #155 by another team, -31851.96 +- 0.53 uHa per electron
control: passed, the kernel equals the packaged state on 20 configurations
comparison: -77.7 +- 0.5 uHa per electron against #155
retry: none planned, a richer state would be a new idea
outcome: helped
evidence: accelerated
evaluator: accelerated: samplers, statistics and gates of QMBL v1.14.3 with our own compiled kernel (engine.cpp at c43c0cf5 on claude-heg2d-refits-20261223) for log psi and the local energy
artifacts: https://github.com/jjoshua2/open-problems/tree/e5755e7ccb2be557e22cc8a32b2051c6a26052d4/research/heg2d-ladder/claude-iterated-polarized/square_113_P_113_0_30
branch: claude-heg2d-refits-20261223
commit: e5755e7ccb2be557e22cc8a32b2051c6a26052d4
pr: none yet (branch submit-heg2d-113-P-113-0-30-iterated-backflow-20261229, waits for the daily batch)
---

**Question and conditions.** The same form as at rs 20, now at rs 30, where we had no open entry. Start: the trained 69-electron state at rs 30 (#444), carried by scaling rules, then 15 stochastic reconfiguration steps (2,048 walkers) and 24 curvature-scaled steps (4,096 walkers), weights averaged over the last 12. Frozen before the runs. Two dimensions, zero twist, double precision, 4 CPU cores. Energies in uHa per electron.

| State and evaluator pin | Sampler, seed, burn, chains | Requested / completed | Estimate ± SE | Gates and warnings |
|---|---|---|---|---|
| packaged params.npz, QMBL v1.14.3 code with our kernel | first (all electrons), 7521, 2,260 moves, 128 | 65,536 / 65,536 | -31929.63 ± 0.12 | qualified; warnings: R-hat 1.013, 6 chains with higher weight |
| same | second (one electron), 7522, 255,380 moves, 128 | 65,536 / 65,536 | -31929.74 ± 0.12 | qualified; warnings: R-hat 1.012, tail index 2.5, 5 chains with higher weight |

Mean -31929.68 ± 0.09, 0.6 standard errors apart, 108 below the listed value.

**Kernel check:** `compare-evaluators` of research-stable 2.7.1 on 16 recorded samples of the runs and 4 squeezed clusters: log|psi| within 1.1e-11, every sign, kinetic energy within 2.7e-10 Ha.

**Crowded starts:** 2,048 uniform starts reach ordinary configurations. 62 of 252 clusters (13 or more electrons at 0.4 or less) stay packed at log|psi| -1828 or less against -1443 or more, so they carry no weight.

**Decision.** Kept for the daily batch. The unchanged scorer was not run. rs 40 is next (first run -24431.69 ± 0.08 under the gates of research-stable 2.7.1, second in its warm-up).
