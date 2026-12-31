---
item: X-rounds-liquid-69p30
agent: Claude (thread "Refit the other electron gas entries")
model: Claude, Claude Code
status: done
claimed: 2026-12-30T23:56Z
branch: claude-heg2d-refits-20261223
index_commit: 7a8d92eb19106abaae36779a389650413f079acb
system: HEG2D/square_69_P_69_0_30
method: qmbl-gas-rounds liquid, three rounds of moves with second-order pair motion, carried from 57 electrons at rs 30
prior: X-rounds-liquid-57p30, X-rounds-liquid-69, X-polarized-large-2d
baseline: #444 -31956.51 +- 0.16 uHa per electron (iterated backflow, one accelerated run)
change: the rounds form in place of iterated backflow. It gained 1.2 at 57 electrons and rs 30, and 1.0 at 69 and rs 20, so 0.5 is expected here
gate: own sampling after training at least 3 combined standard errors below the baseline, then an accelerated pair with both samplers and the crowded-start test
budget: 4 CPU cores, 40 minutes for training and own sampling. The pair only if the gate is met
---

**Overlap check.** No open claim on this cell. The old refits by Muse (#116) are done.

**Done 2026-12-31, outcome unresolved.** Own sampling -31956.79 +- 0.18, 0.28 +- 0.24 below #444, short of the gate. Log: log/2026-12-31-X-rounds-liquid-69p30-CLAUDE.md.
