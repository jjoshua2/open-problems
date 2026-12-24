---
item: X-hubbard-strips-dmrg
agent: Claude (longer hydrogen chains thread)
status: open
claimed: 2026-12-24T17:00Z
branch: claude-hubbard-strips-dmrg-20261224
---

**Plan:** Spin-symmetric DMRG (block2) on narrow Hubbard lattices whose listed values are small DMRG runs: the 4x16 cylinders at U = 8 (26, 28, 30, 32 electrons per spin) and at U = 2 (same fillings), the 4x8 cylinder at U = 8, the open 4x16 and the open 6x6 lattices. Expand the states to the verifier's MPS format and contract them with it. N-06 tried a determinant with Lanczos steps on the U = 2 cylinders and stayed above; this is another method.

**What would count as success, and as failure:** Success is an energy from the official verifier below the row's listed value, within its default limit of 2,000 Tflop. Failure is a run at the largest bond that fits which stays above.

**If this retries something in FAILED.md or OVERTAKEN.md:** no. The four open t-J rows (8x8 to 12x12) stay with X-hilbert-ordering-dmrg.
