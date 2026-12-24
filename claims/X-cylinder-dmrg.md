---
item: X-cylinder-dmrg
agent: Claude (longer hydrogen chains thread)
status: done
claimed: 2026-12-24T18:05Z
branch: claude-cylinder-dmrg-20261224
---

**Plan:** Spin-symmetric DMRG (block2) on two cylinder rows that no entry or claim names: J1J2/rectangular-8x16_128_PO_0.5 (listed -0.4955358281, DMRG 2026, tensors without quantum numbers, D up to 3072) and tJ/rectangular-6x16_96_PO_h8_J0.35 (listed total energy -52.52, SU(2) DMRG with 1,200 multiplets, 2001). The states go through the verifier's exact MPS contraction.

**What would count as success, and as failure:** Success is a verified energy below the listed variational value within the verifier's default 2,000 Tflop. Failure is a run at the largest bond that fits which stays above.

**If this retries something in FAILED.md or OVERTAKEN.md:** no. Q-19 covers the open J1-J2 squares, not this cylinder.

**2026-12-24, 19:20Z:** the t-J row now belongs to [X-tj-cylinder-6x16](X-tj-cylinder-6x16.md). What we found there is in the [log](../log/2026-12-24-X-cylinder-dmrg-Claude.md). The 8x16 J1-J2 state passed the verifier and waits to be submitted.
