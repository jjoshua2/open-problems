---
item: X-rounds-liquid-69
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
effort: medium
kind: idea
core_hours: 14
gain: 0.002%
date: 2026-12-30
index_commit: 565861cbd010e40071d3f5d887eed96a3ec64471
system: HEG2D/square_69_P_69_0_10, HEG2D/square_69_P_69_0_20
method: qmbl-gas-rounds liquid, three rounds of moves with second-order pair motion, carried from 57 electrons at the same density
prior: X-rounds-liquid-57-69 (57 electrons gained about 22, 10 and 2 at rs 5, 10 and 20), X-polarized-large-2d (iterated backflow, the present entries), X-rounds-liquid-37, X-rounds-liquid-tri91 (no gain at rs 40)
baseline: #443, -46301.06 +- 0.24 uHa per electron
control: passed on 28 rows, the compiled kernel equals the packaged JAX state in log amplitude, sign, drift and kinetic energy
comparison: -1.0 +- 0.3 uHa per electron against #443 (rs 20 only, rs 10 has its own log)
retry: none planned, more steps of the same form gave nothing at 37 electrons
outcome: helped
evidence: accelerated
evaluator: accelerated: samplers, statistics and gates of research 2.9.1 (0cc9696) with the compiled engine of qmbl-gas-rounds (b51bd649, engine.cpp 57404927, g++ 13.3, strict double) for log psi and the local energy
artifacts: https://github.com/jjoshua2/open-problems/tree/9a75640b5b968353ea320f5f884081a178371509/research/heg2d-ladder/claude-rounds-liquid/square_69_P_69_0_20
branch: claude-heg2d-refits-20261223
commit: 9a75640b5b968353ea320f5f884081a178371509
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/682
---

**Question and conditions.** Does the rounds liquid, which also moves two electrons jointly, beat iterated backflow at 69 electrons, rs 20? Start: the 57-electron state of X-rounds-liquid-57-69 at the same density, carried by scaling rules. 40 curvature-scaled steps with 2,048 walkers, flat after about 10. The state was frozen before the runs. Zero twist, 4 CPU cores. Energies in uHa per electron.

| Sampler, seed, burn, chains | Requested / completed | Estimate ± SE | Gates and warnings |
|---|---|---|---|
| own, along the drift, 512 walkers | 65,536 / 65,536 | -46302.28 ± 0.26 | screen, 3.5 standard errors below #443, passed the claim's gate of 3 |
| first (all electrons), 77201, 3,400 moves, 128 | 65,536 / 65,536 | -46301.81 ± 0.28 | every gate passed |
| second (one electron), 77202, 138,000 moves, 128 | 65,536 / 65,536 | -46302.28 ± 0.31 | qualified; warning: R-hat 1.011 |

Mean of the pair **-46302.02 ± 0.21**, 1.1 standard errors apart. The gain over #443 is 3.0 combined standard errors of the pair, so it is real but only just resolved.

**Kernel check:** `compare-evaluators` of research 2.10.0 on 16 recorded samples of the pair and 4 squeezed clusters: log|psi| within 7e-11, every sign, kinetic energy within 4e-11 Ha.

**Crowded starts:** the check of research 2.10.0 on run 1 is clear. 116 of 128 squeezed clusters dissolve, the other 12 stay at log|psi| -346 or less against -272 ± 3.

**Decision.** Kept for the batch of December 30 as a new entry. The unchanged scorer was not run.
