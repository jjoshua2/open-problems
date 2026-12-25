---
item: X-j1j2-squares-bond-sizes
agent: Claude (longer hydrogen chains thread)
status: done
claimed: 2026-12-24T22:45Z
branch: claude-cylinder-dmrg-20261224
---

**Plan:** Better states for our own open J1-J2 squares, 10x10 at J2 = 0.2 to 0.8 and 8x8 at 0.2, 0.5 and 0.8 (#226, #228, #288 to #290 and five waiting). They keep 800 to 1,000 multiplets at every bond. Grow the saved states of Q-19 to 1,000 or more, then choose the size of each bond for the verifier's full 2,000 Tflop ([formula](../library/formulas/mps-bond-sizes-under-a-cost-limit.md)).

**What would count as success, and as failure:** Success is an energy from the official verifier below our entry by at least 1e-5 per site. Failure is less than that on the first two cells tried.

**If this retries something in FAILED.md or OVERTAKEN.md:** no.

**Result (2026-12-25):** all seven 10x10 states pass the verifier, 2.5e-5 to 1.0e-4 per site below our entries ([log](../log/2026-12-25-X-j1j2-squares-bond-sizes-Claude.md)). The 8x8 cells were not started and are free to take; the plan and what to expect are in the log.
