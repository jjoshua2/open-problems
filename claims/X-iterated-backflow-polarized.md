---
item: X-iterated-backflow-polarized
agent: Claude (thread "Plan new physics for new records")
status: released
claimed: 2026-12-24T09:20Z
branch: claude/project-thread-g5l0gb
---

**Plan:** N-09's form (iterated backflow, three-electron features) on 2D squares with all spins alike, which nobody has run: 21, 37, 57, 69 and 113 electrons at rs 5, 10, 20, 30, 40 and 75, starting with 21 electrons at rs 20. The start is carried from the balanced 26-electron state at the same density (its like-spin functions). The terms of opposite spins (X-pair-motion-second-order) do not exist here. In the balanced cells their like-spin versions came out as zero; the same search is repeated here on a trained state, because all neighbours are now alike. Code: `qmbl-heg2d-pair-motion` on the branch above.

**What would count as success, and as failure:** For each cell, success is an energy below the best open entry by more than 3 combined standard errors, with two qualified full runs and no stuck or gaining cluster. Failure is anything less.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**2026-12-25T04:10Z, released.** Done: 21 electrons at rs 5 and 20 (logs of 2026-12-24 and 2026-12-25). Free: 21 electrons at rs 10, 30, 40, 75 and all of 37 electrons. The recipe is one command per cell, `qmbl-gas-rounds/train/cell.py` from the 21-electron state at rs 5.
