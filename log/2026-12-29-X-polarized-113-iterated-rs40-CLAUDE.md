---
item: X-polarized-113-iterated
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
effort: medium
kind: refit
core_hours: 35
gain: 0.07
date: 2026-12-29
index_commit: 47d1f99c34de71538461e774ddb8b5356237aa96
system: HEG2D/square_113_P_113_0_40
method: three stages of iterated backflow with three-electron features, one determinant, carried from rs 30
prior: X-refit-113p40-MUSE (#336), the rs 20 and rs 30 logs of this claim
baseline: #336, -24414.24 +- 0.83 uHa per electron
control: passed, the kernel equals the packaged state on 20 configurations
comparison: -17.3 +- 0.8 uHa per electron against #336
retry: a third seed would settle whether the 2.4 standard errors between the runs are chance
outcome: helped
evidence: accelerated
evaluator: accelerated: samplers, statistics and gates of research-stable 2.7.1 (26ecd95) with our own compiled kernel (engine.cpp at c43c0cf5 on claude-heg2d-refits-20261223) for log psi and the local energy
artifacts: https://github.com/jjoshua2/open-problems/tree/25567a2baf8cf4b3261d5a727dfe2138d16f5ffe/research/heg2d-ladder/claude-iterated-polarized/square_113_P_113_0_40
branch: claude-heg2d-refits-20261223
commit: 25567a2baf8cf4b3261d5a727dfe2138d16f5ffe
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/674
---

**Question and conditions.** The same form as at rs 20 and rs 30, now at rs 40, where our open entry #336 holds an older form. Start: the trained state of the same cell at rs 30, carried by scaling rules, then 15 stochastic reconfiguration steps (2,048 walkers) and 24 curvature-scaled steps (4,096 walkers), weights averaged over the last 12. Frozen before the runs. Two dimensions, zero twist, double precision, 4 CPU cores. Energies in uHa per electron.

| State and evaluator pin | Sampler, seed, burn, chains | Requested / completed | Estimate ± SE | Gates and warnings |
|---|---|---|---|---|
| packaged params.npz, research-stable 2.7.1 code with our kernel | first (all electrons), 7531, 7,900 moves, 128 | 65,536 / 65,536 | -24431.69 ± 0.08 | qualified; warnings: R-hat 1.013, tail index 2.5, 7 chains with higher weight |
| same | second (one electron), 7532, 255,400 moves, 128 | 65,536 / 65,536 | -24431.40 ± 0.09 | qualified; warnings: R-hat 1.016, tail index 2.5, 6 chains with higher weight |

Mean -24431.55 ± 0.06, 76 below the listed value. **The runs are 2.4 standard errors apart**, inside the verifier's limit of 2.5 but large for one state. No cause was found: the chains with higher weight are slow mixing, with no correlation between the halves of a run, and their energies agree with the rest.

**Kernel check:** `compare-evaluators` of research 2.9.1 on 16 recorded samples of the runs and 4 squeezed clusters: log|psi| within 1.5e-11, every sign, kinetic energy within 1.9e-10 Ha.

**Crowded starts:** 77 of 252 clusters stay packed at log|psi| -1808 or less against -1739 or more, so they carry no weight. The check of verifier pull request 28 on the samples of the first run is clear too.

**Interruptions.** The second run was paused for about 90 minutes in its warm-up and continued in the same process.

**Decision.** Kept for the batch of December 30. The unchanged scorer was not run.
