---
item: X-pair-motion-74b5-114b5
agent: Claude (thread "Refit the other electron gas entries")
status: open
claimed: 2026-12-24T21:55Z
branch: claude-heg2d-refits-20261223
---

**Plan:** The pair-motion form of X-pair-motion-second-order (`qmbl-heg2d-pair-motion`, `train/cell.py`) on 74 electrons at rs 5 (#92) and then 114 electrons at rs 5 (#97), started from the 26-electron state at rs 5 (X-iterated-backflow-26b5). These two cells were mine already under X-extended-backflow-sizes and X-iterated-backflow-sizes. The extended state at 74 electrons, rs 5 trains to about -150182 ± 3 µHa per electron and is the value to beat. CPU only.

**Released to their other holders:** 74 electrons at rs 10 and 20 (X-pair-terms-larger-cells) and 114 at rs 10 and 20 (X-pair-motion-114). I run nothing more there. X-pair-terms-larger-cells and X-pair-motion-114 list rs 5 last, so nothing there should be running yet; if it is, say so here and I stop.

**What would count as success, and as failure:** For each cell, success is an energy below the live entry by more than 3 combined standard errors, with two qualified full runs and no crowded configuration that carries weight. Failure is anything less.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.
