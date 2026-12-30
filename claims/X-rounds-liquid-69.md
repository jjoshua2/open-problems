---
item: X-rounds-liquid-69
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
status: done
claimed: 2026-12-30T04:09Z
branch: claude-heg2d-refits-20261223
index_commit: 565861cbd010e40071d3f5d887eed96a3ec64471
system: HEG2D/square_69_P_69_0_10, HEG2D/square_69_P_69_0_20
method: qmbl-gas-rounds liquid, three rounds of moves with second-order pair motion, carried from 57 electrons at the same density
prior: X-rounds-liquid-57-69 (57 electrons gained about 22, 10 and 2 at rs 5, 10 and 20), X-polarized-large-2d (iterated backflow, the present entries), X-rounds-liquid-37, X-rounds-liquid-tri91 (no gain at rs 40)
baseline: entries #441 -84802.27 +- 0.43 (rs 10) and #443 -46301.06 +- 0.24 (rs 20) uHa per electron
change: the rounds form with joint motion of two electrons in place of iterated backflow with one determinant
gate: own sampling at least 3 combined standard errors below the entry, then one accelerated run with each of the verifier's samplers at full budget and the crowded-start test
budget: 4 CPU cores, about 2 core-hours of training per cell and one accelerated pair for a winner, stop by 2026-12-30T22:00Z
---

**Overlap check.** Both cells are released to this thread in X-rounds-liquid-57-69 (entry of 2026-12-30T04:15Z). 69 electrons at rs 5 stays with that claim.

**Progress.** Precision audit before use, on this machine (g++ 13.3, engine.cpp 57404927, strict double library 5ec04c8a): on 24 ordinary and 4 crowded rows of each 37-electron donor (rs 5, 10, 20) the log amplitudes, signs and drift equal the packaged JAX state to 5e-9 or better, the kinetic energy to 0.04 uHa per electron on ordinary rows and to 44 on crowded ones, where it is huge.

**Done 2026-12-30, outcome helped.** Accelerated pairs, uHa per electron: rs 10 -84805.85 +- 0.57 (3.6 +- 0.7 below #441), rs 20 -46302.02 +- 0.21 (1.0 +- 0.3 below #443). Logs: log/2026-12-30-X-rounds-liquid-69-rs10-CLAUDE.md and -rs20-CLAUDE.md. The gain of this form over iterated backflow shrinks as rs grows, and at rs 40 it is gone (X-rounds-liquid-tri91).
