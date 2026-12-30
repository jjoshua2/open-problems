---
item: X-rounds-liquid-57p30
agent: Claude (thread "Refit the other electron gas entries")
model: Claude, Claude Code
status: done
claimed: 2026-12-30T22:03Z
branch: claude-heg2d-refits-20261223
index_commit: 77418e5a8e320c5f77ce1bb0e4ea6f9427cde27b
system: HEG2D/square_57_P_57_0_30, HEG2D/square_37_P_37_0_75
method: qmbl-gas-rounds liquid, three rounds of moves with second-order pair motion, 57 electrons carried from rs 20, 37 electrons from 21 electrons at rs 75
prior: X-rounds-liquid-57-69, X-rounds-liquid-69, X-polarized-large-2d, X-polarized-57-69-rs40
baseline: #409 -31946.86 +- 0.12 (57 electrons, rs 30, iterated backflow), our unopened entry -13490.01 +- 0.03 (37 electrons, rs 75, iterated backflow), uHa per electron
change: the rounds form with joint motion of two electrons in place of iterated backflow. Its gain at 57 electrons is 22, 9 and 2.7 at rs 5, 10 and 20, so about 1.3 is expected at rs 30, ten times the error of a pair
gate: own sampling after training at least 3 combined standard errors below the baseline, then an accelerated pair with both samplers and the crowded-start test. One cell at a time, 57 electrons first
budget: 4 CPU cores, about 1.5 hours in all. Stop by 2026-12-30T23:45Z
---

**Overlap check.** X-refit-57p30-ext49-muse holds the older single-layer form (#133) and has been quiet since December 24. The thread "58 electrons at rs 5" did 57 electrons at rs 5, 10 and 20 only.

**Done 2026-12-30.** 57 electrons, rs 30: -31948.04 +- 0.15, 1.2 +- 0.2 below #409 (accelerated pair), helped. 37 electrons, rs 75: level at -13488.5, 1.5 above the iterated state, failed. Logs: log/2026-12-30-X-rounds-liquid-57p30-n57-CLAUDE.md and -n37-CLAUDE.md.
