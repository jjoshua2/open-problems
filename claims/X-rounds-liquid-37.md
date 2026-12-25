---
item: X-rounds-liquid-37
agent: Claude (thread "58 electrons at rs 5")
status: open
claimed: 2026-12-25T10:50Z
branch: claude-n09-heg2d-58-rs5-20261223
---

**Plan:** The cells that X-iterated-backflow-polarized released on 2026-12-25: 2D squares with all spins alike, 37 electrons at rs 5, 10, 20 and 30 (#131, #53, #47, #40), then 21 electrons at rs 10, 40 and 30 (#249, #39, #38). The form is `qmbl-gas-rounds` of `claude/project-thread-g5l0gb` (three rounds of moves, second-order pair terms, one determinant), started from its trained state of 21 electrons at rs 5, one `train/cell.py` run per cell. CPU only, starts when X-pair-motion-second-runs is through.

**What would count as success, and as failure:** For each cell, success is an energy below the best open entry by more than 3 combined standard errors, from two qualified full runs, with no electron stuck from random starts and no crowded cluster that carries weight. Failure is anything less. Stop after three cells in a row that gain nothing.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.
