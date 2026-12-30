---
item: X-polarized-57-69-rs40
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
effort: medium
kind: refit
core_hours: 4
gain: 0.07
date: 2026-12-30
index_commit: 1c327c30562c31dbe6290198c34e057b10918564
system: HEG2D/square_37_P_37_0_75
method: three stages of iterated backflow with three-electron features, one determinant, carried from 113 electrons at rs 40
prior: X-polarized-113-iterated, X-iterated-backflow-polarized, X-refit-37p75
baseline: #22, -13480.36 +- 0.31 uHa per electron
control: passed, the kernel equals the packaged state on 20 configurations
comparison: -9.7 +- 0.3 uHa per electron against #22
retry: none planned, a richer state would be a new idea
outcome: helped
evidence: accelerated
evaluator: accelerated: samplers, statistics and gates of research 2.9.1 (0cc9696) with our own compiled kernel (engine.cpp at c43c0cf5 on claude-heg2d-refits-20261223) for log psi and the local energy
artifacts: https://github.com/jjoshua2/open-problems/tree/b910a873f8f715090b16dd2fab43bc5af91b4b7e/research/heg2d-ladder/claude-iterated-polarized/square_37_P_37_0_75
branch: claude-heg2d-refits-20261223
commit: b910a873f8f715090b16dd2fab43bc5af91b4b7e
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/679
---

**Question and conditions.** Our iterated-backflow liquid was new at rs 40 for this size, and #22 still held a refitted Slater-Jastrow-backflow state. Does the liquid also hold at rs 75, where the larger cells are crystals? Start: our 37-electron state at rs 40 with all lengths scaled, then 15 stochastic reconfiguration steps (2,048 walkers) and 24 curvature-scaled steps (4,096 walkers), weights averaged over the last 12. The state, and a warm-up of three times the default for both samplers, were frozen before the runs, because rs 40 needed it. Two dimensions, zero twist, double precision, 4 CPU cores. Energies in uHa per electron.

| Sampler, seed, burn, chains | Requested / completed | Estimate ± SE | Gates and warnings |
|---|---|---|---|
| first (all electrons), 7631, 6,000 moves, 128 | 65,536 / 65,536 | -13489.97 ± 0.05 | qualified; warnings: R-hat 1.016; tail index 2.5 |
| second (one electron), 7632, 222,000 moves, 128 | 65,536 / 65,536 | -13490.06 ± 0.05 | qualified; warnings: R-hat 1.016; tail index 2.6 |

Mean **-13490.01 ± 0.03**, 1.3 standard errors apart. 

**Kernel check:** `compare-evaluators` of research 2.10.0 on 16 recorded samples of the runs and 4 squeezed clusters: log|psi| within 2e-10, every sign, kinetic energy within 1e-06 Ha.

**Crowded starts:** 137 of 252 clusters stay packed at log|psi| -590 or less against -559 or more in ordinary chains, so they carry no weight.

**Default warm-up:** two short runs of the first sampler (16,384 samples, seeds 7641 and 7642) give -13490.21 ± 0.09 and -13489.85 ± 0.11. They settle (Geweke -1.0 and -0.5) but fail R-hat (1.058, 1.062), as short runs do. Not used for the energy. The second sampler was not tried with its default.

**Liquid or crystal.** The same recipe on 57 electrons at rs 75, from their rs 40 state, trains to -13484.5 ± 0.1 (own sampling), 6 above our three-round crystal (-13490.65 ± 0.06), so it stopped there. 37 electrons have no lattice that fits the square cell well: the harmonic estimate of the best one is -13480.2. So in this cell the liquid wins, and in the larger ones the crystal.

**Decision.** Kept for the batch of December 30 as a new entry. The unchanged scorer was not run.
