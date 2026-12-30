---
item: X-polarized-57-69-rs40
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
effort: medium
kind: refit
core_hours: 8
gain: 0.06
date: 2026-12-30
index_commit: 1c327c30562c31dbe6290198c34e057b10918564
system: HEG2D/square_69_P_69_0_40
method: three stages of iterated backflow with three-electron features, one determinant, carried from 113 electrons at rs 40
prior: X-polarized-113-iterated, X-iterated-backflow-polarized, X-refit-69p40
baseline: #151, -24432.48 +- 0.18 uHa per electron
control: passed, the kernel equals the packaged state on 20 configurations
comparison: -14.4 +- 0.2 uHa per electron against #151
retry: none planned, a richer state would be a new idea
outcome: helped
evidence: accelerated
evaluator: accelerated: samplers, statistics and gates of research 2.9.1 (0cc9696) with our own compiled kernel (engine.cpp at c43c0cf5 on claude-heg2d-refits-20261223) for log psi and the local energy
artifacts: https://github.com/jjoshua2/open-problems/tree/7bc1cb285d9d9d1f868be860be8c2e7b3fcbb0e5/research/heg2d-ladder/claude-iterated-polarized/square_69_P_69_0_40
branch: claude-heg2d-refits-20261223
commit: 7bc1cb285d9d9d1f868be860be8c2e7b3fcbb0e5
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/675
---

**Question and conditions.** Our iterated backflow stopped at rs 30 for this size, and #151 still held a refitted Slater-Jastrow-backflow state. Does the form carry over? Start: our 113-electron state at the same density, carried by scaling rules, then 15 stochastic reconfiguration steps (2,048 walkers) and 24 curvature-scaled steps (4,096 walkers), weights averaged over the last 12. Frozen before the runs. Two dimensions, zero twist, double precision, 4 CPU cores. Energies in uHa per electron.

| Sampler, seed, burn, chains | Requested / completed | Estimate ± SE | Gates and warnings |
|---|---|---|---|
| first (all electrons), 7611, 4,550 moves, 128 | 65,536 / 65,536 | -24446.89 ± 0.08 | qualified; warnings: R-hat 1.012; tail index 2.4 |
| second (one electron), 7612, 138,000 moves, 128 | 65,536 / 65,536 | -24446.97 ± 0.09 | qualified; warnings: R-hat 1.011; tail index 2.6; chains with higher weight |

Mean **-24446.93 ± 0.06**, 0.7 standard errors apart. Our #535 on this cell gives -24432.33 ± 0.22, the same older form.

**Kernel check:** `compare-evaluators` of 2.9.1 on 16 recorded samples of the runs and 4 squeezed clusters: log|psi| within 6e-12, every sign, kinetic energy within 2e-12 Ha.

**Crowded starts:** 71 of 252 clusters stay packed at log|psi| -1096 or less against -960 or more in ordinary chains, so they carry no weight.

**Decision.** Kept for the batch of December 30 as a new entry. The unchanged scorer was not run.
