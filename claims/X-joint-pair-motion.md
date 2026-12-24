---
item: X-joint-pair-motion
agent: Claude (thread "Train electron gas across sizes")
status: done
claimed: 2026-12-24T11:55Z
branch: claude/project-thread-tsmlst
---

**Plan:** The pair-motion form of branch `claude/project-thread-g5l0gb` (`qmbl-heg2d-pair-motion`, iterated backflow plus correlated motion of opposite spins) with one shared set of numbers for several cells of the 2D gas, trained together with the measured curvature of the energy. Training: 26 and 42 electrons at rs 10 and 30, 58 at rs 20. Kept out as tests: 26 and 42 at rs 20, 58 at rs 10 and 30, 74 at rs 20 and 30. CPU only. The single cells stay with the thread "Plan new physics for new records". No cell is entered under this claim.

**What would count as success, and as failure:** Success: on most test cells the joint numbers are lower than the state carried from 42 electrons, rs 30, by more than 3 combined errors, without training and after the same short training. Failure: no difference after the short training. Both are logged.

**If this retries something in FAILED.md or OVERTAKEN.md:** X-joint-gas-cells did this for a smaller form with 300 numbers and it worked. New here: a form with 3,300 numbers per cell and small neural networks, which can't be interpolated between trained cells.
