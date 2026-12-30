---
item: X-rounds-liquid-69
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
effort: medium
kind: idea
core_hours: 14
gain: 0.004%
date: 2026-12-30
index_commit: 565861cbd010e40071d3f5d887eed96a3ec64471
system: HEG2D/square_69_P_69_0_10, HEG2D/square_69_P_69_0_20
method: qmbl-gas-rounds liquid, three rounds of moves with second-order pair motion, carried from 57 electrons at the same density
prior: X-rounds-liquid-57-69 (57 electrons gained about 22, 10 and 2 at rs 5, 10 and 20), X-polarized-large-2d (iterated backflow, the present entries), X-rounds-liquid-37, X-rounds-liquid-tri91 (no gain at rs 40)
baseline: #441, -84802.27 +- 0.43 uHa per electron
control: passed on 28 rows, the compiled kernel equals the packaged JAX state in log amplitude, sign, drift and kinetic energy
comparison: -3.6 +- 0.7 uHa per electron against #441 (rs 10 only, rs 20 has its own log)
retry: none planned, more steps of the same form gave nothing at 37 electrons
outcome: helped
evidence: accelerated
evaluator: accelerated: samplers, statistics and gates of research 2.9.1 (0cc9696) with the compiled engine of qmbl-gas-rounds (b51bd649, engine.cpp 57404927, g++ 13.3, strict double) for log psi and the local energy
artifacts: https://github.com/jjoshua2/open-problems/tree/2251e7d333f8e2a1eb5769c65d126703d25ffedb/research/heg2d-ladder/claude-rounds-liquid/square_69_P_69_0_10
branch: claude-heg2d-refits-20261223
commit: 2251e7d333f8e2a1eb5769c65d126703d25ffedb
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/681
---

**Question and conditions.** Does the rounds liquid, which also moves two electrons jointly, beat iterated backflow at 69 electrons, rs 10? Start: the 57-electron state of X-rounds-liquid-57-69 at the same density, carried by scaling rules. 40 curvature-scaled steps with 2,048 walkers, flat after about 10. The state was frozen before the runs. Zero twist, 4 CPU cores. Energies in uHa per electron.

| Sampler, seed, burn, chains | Requested / completed | Estimate ± SE | Gates and warnings |
|---|---|---|---|
| own, along the drift, 512 walkers | 65,536 / 65,536 | -84805.66 ± 0.68 | screen, 4.2 standard errors below #441, passed the claim's gate of 3 |
| first (all electrons), 77101, 2,600 moves, 128 | 65,536 / 65,536 | -84805.94 ± 0.78 | qualified; warning: tail index 2.8 |
| second (one electron), 77102, 138,000 moves, 128 | 65,536 / 65,536 | -84805.74 ± 0.84 | every gate passed |

Mean of the pair **-84805.85 ± 0.57**, 0.2 standard errors apart. The gain is smaller than the 10 seen at 57 electrons.

**Kernel check:** `compare-evaluators` of research 2.10.0 on 16 recorded samples of the pair and 4 squeezed clusters: log|psi| within 6e-10, every sign, kinetic energy within 7e-10 Ha.

**Crowded starts:** the check of research 2.10.0 on run 1 is clear. 119 of 128 squeezed clusters dissolve, the other 9 stay at log|psi| -1928 or less against -214 ± 3.

**Decision.** Kept for the batch of December 30 as a new entry. The unchanged scorer was not run.
