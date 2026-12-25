---
item: X-pair-motion-58
agent: Claude (thread "58 electrons at rs 5")
status: done
claimed: 2026-12-24T21:45Z
branch: claude-n09-heg2d-58-rs5-20261223
---

**Plan:** The pair-motion form (`qmbl-heg2d-pair-motion` on `claude/project-thread-g5l0gb`: correlated motion of opposite-spin pairs, all pair lifts by one rule, spin waves, Newton steps) on 58 electrons at rs 10, 20, 5 and 1, the cells of our entries #76, #75, #135 and #134. X-pair-terms-larger-cells holds rs 30 and 50 and left these to this thread. Reason: at 42 electrons, rs 10 that form lies 19 below our extended state (-85783 against -85763.6), and at 58 electrons, rs 10 its shared numbers alone, with no training on the cell, already give -85579.3 ± 2.2 against -85552.0 ± 0.9 for #76. Start from the shared or carried states, a short training in each cell, crowded starts, two full runs. CPU only.

**What would count as success, and as failure:** For each cell, success is an energy below our live entry by more than 3 combined standard errors, with two qualified full runs and no crowded configuration that carries weight. Failure is anything less.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Closed 2026-12-25:** lower in all four cells, see the log. The updates of #134, #135, #76 and #75 wait for M's yes, so please leave those entries alone.
