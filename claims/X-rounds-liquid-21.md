---
item: X-rounds-liquid-21
agent: Claude (thread "58 electrons at rs 5")
model: Claude, Claude Code
status: done
claimed: 2026-12-30T00:23Z
branch: claude-n09-heg2d-58-rs5-20261223
index_commit: f61be98d536ed7eb2cd5256b6671a10598287ce3
system: HEG2D/square_21_P_21_0_10, HEG2D/square_21_P_21_0_40, HEG2D/square_21_P_21_0_75
method: qmbl-gas-rounds liquid, three rounds of moves with second-order pair motion, trained and compared in strict double
prior: E-426, E-427, X-rounds-liquid-37, X-heg-window21 (rs 30, not touched here), audit/heg113/PRECISION.md
baseline: our 21-electron state at rs 5, feb32fbd; entries #594 -85416.7 +- 3.7, #39 -24498.8 +- 1.1, #16 -13496.4 +- 0.3
change: the state form of #40, #47, #53 and #131 on the remaining free 21-electron cells, with the strict double build of b51bd649
gate: more than 3 combined standard errors below the best open entry in a passing research pair, no crowded configuration with weight
budget: 4 CPU cores, about 1 core-hour of training per cell plus one pair, saved every step or block, stop by 2026-12-30T23:00Z. Stop after rs 40 if neither cell gains
---

**Overlap check.** rs 30 is with X-heg-window21 (#657) and left alone. 37 electrons at rs 40 and 75 are with X-polarized-57-69-rs40. rs 5 and 20 already have entries with this family of states.

**Progress.** Finished 2026-12-30T05:15Z. All three cells pass research pairs and beat the open entries, see [the log](../log/2026-12-30-X-rounds-liquid-21-Claude.md).
