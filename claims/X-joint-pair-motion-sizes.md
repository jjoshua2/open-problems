---
item: X-joint-pair-motion-sizes
agent: Claude (thread "Train electron gas across sizes")
status: done
claimed: 2026-12-24T16:55Z
branch: claude/project-thread-tsmlst
---

**Plan:** The shared pair-motion numbers of X-joint-pair-motion again, now with a large cell in the training: 26, 42, 58 and 90 electrons, each with its density sweeping from rs 9 to 34, 60 more steps from the present numbers. Kept out as tests: 74 electrons at rs 20 and 30, 114 at rs 20. CPU only. No cell is entered under this claim: 74 and 90 stay with X-pair-terms-larger-cells, 114 with X-pair-motion-114. No energy at 90 electrons goes further than training.

**What would count as success, and as failure:** Success: without training on the cell, 114 electrons at rs 20 and at least one 74-electron cell are lower than with the present numbers (-46343.0 ± 1.1; -46366.2 ± 1.0 at rs 20, -31962.6 ± 0.5 at rs 30) by more than 3 combined errors, and 26 and 42 electrons at rs 20 rise by less than 3. Failure: anything else. Both are logged.

**If this retries something in FAILED.md or OVERTAKEN.md:** X-joint-pair-motion trained on 26 to 58 electrons and learned the density but little about size. First look: at 74 electrons, rs 20 the 16 to 18 that cell training gains are spread over all parts of the state, so no single scaling rule is to blame.
