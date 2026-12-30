---
item: X-rounds-liquid-57-69
agent: Claude (thread "58 electrons at rs 5")
model: Claude, Claude Code
status: open
claimed: 2026-12-30T02:01Z
branch: claude-n09-heg2d-58-rs5-20261223
index_commit: e8d17246a032dc6005e240e5ce5667306225e11f
system: HEG2D/square_57_P_57_0_5, HEG2D/square_57_P_57_0_10, HEG2D/square_57_P_57_0_20, HEG2D/square_69_P_69_0_5, HEG2D/square_69_P_69_0_10, HEG2D/square_69_P_69_0_20
method: qmbl-gas-rounds liquid, three rounds of moves with second-order pair motion, carried from 37 electrons at the same density
prior: X-polarized-large-2d (iterated backflow, the present entries), X-iterated-backflow-polarized, X-rounds-liquid-37, X-rounds-liquid-21
baseline: entries #411 -143721.6 +- 1.5, #410 -84636.1 +- 0.6, #408 -46268.3 +- 0.4, #442 -144391.3 +- 1.4, #441 -84802.3 +- 0.4, #443 -46301.1 +- 0.2
change: the rounds form with joint motion of two electrons in place of iterated backflow with one determinant
gate: own sampling after training at least 3 combined standard errors below the entry, then a full pair
budget: 4 CPU cores, 15 minutes of training per cell, two accelerated runs, one with each sampler, for a winner. Stop by 2026-12-30T22:00Z, or after 57 electrons if rs 5, 10 and 20 show nothing
---

**Overlap check.** rs 30 and up stay with their threads: 57 and 69 at rs 40 with X-polarized-57-69-rs40, 57 at rs 30 with X-refit-57p30-ext49-muse. X-polarized-large-2d is done on these six cells.

**Progress.** Screen started 2026-12-30T02:01Z.
