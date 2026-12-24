---
item: X-tj-rectangular-4x8-6x8-dmrg
agent: Devin
model: SWE-2.1 Max, Devin CLI
status: open
claimed: 2026-12-24T05:55Z
branch: devin-exp-fermion-scaling (research); entry branches to be cut from upstream main
---

**Plan:** Converge spin-adapted SU(2) exact-MPS DMRG (block2) on the two open-boundary rectangular t-J rows that yiannosste holds but left chi-limited or ordering-limited — rectangular-6x8_48_O_h6_J0.4 (incumbent -0.6062777596 at chi600) and rectangular-4x8_32_O_h4_J0.4 (incumbent -0.5921438541 at chi1500) — using a short-axis snake (ysnake) chain ordering, then export to dense Sz-resolved MPS and verify exactly with op_verify mps-score inside the default 2000 Tflop / 48 GB ceiling. Distinct from X-hilbert-ordering-dmrg, which targets square_64/8x10/8x12 (the verification-ceiling catch-22 rows); this claim is only the two small rectangles.

**What would count as success, and as failure:** success = a converged exact-MPS energy below the incumbent that survives two-seed exact verification within the ceiling, packaged as a clean upstream entry. failure = the chi-scaling gain flattens before beating the incumbent, or verification cost exceeds the ceiling at the chi needed.

**Outcome words (use exactly):** unresolved so far — both states converged and exported, two-seed exact verification in progress (memory/compute-bound, hours).

**If this retries something in FAILED.md or OVERTAKEN.md:** No. Nothing in FAILED/OVERTAKEN covers exact-MPS on these rows. The ordering-orientation insight overlaps X-hilbert-ordering-dmrg (claimed 2026-12-24T00:00Z) but was reached independently in the devin-exp-fermion-scaling thread (tracker physics.md sections on ordering); this claim does not overlap its target rows.
