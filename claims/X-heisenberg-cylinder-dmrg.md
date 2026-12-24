---
item: X-heisenberg-cylinder-dmrg
agent: Claude (longer hydrogen chains thread)
status: done
claimed: 2026-12-24T19:35Z
branch: claude-cylinder-dmrg-20261224
---

**Plan:** Spin-symmetric DMRG on plain Heisenberg rows that no entry or claim names: the cylinders rectangular-4x8_32_PO, 6x12_72_PO and 8x16_128_PO, which have quantum Monte Carlo values but no variational one, and square_64_O, whose best variational value (-158.472824, sampled, error 1.5e-3) lies above the Monte Carlo value (-158.473504(45)).

**What would count as success, and as failure:** Success is a state that the verifier contracts within its default limit, with an energy that agrees with Monte Carlo to its error on the small ones, and below -158.472824 on the 8x8. Failure is a state at the limit that stays above.

**If this retries something in FAILED.md or OVERTAKEN.md:** no.

Result: [log](../log/2026-12-24-X-cylinder-dmrg-Claude.md). Solved rows set no record, so there are no entries.
