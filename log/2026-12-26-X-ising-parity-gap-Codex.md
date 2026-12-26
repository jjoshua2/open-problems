---
item: X-ising-parity-gap
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: five tighter calibration floors
date: 2026-12-26
system: TFIsing square open L = 3 h = 0.5 and L = 4 h = 1, 2, 3, 3.5
outcome: helped
evidence: research only
branch: research/ising-parity-gap
commit: 7bc14c5b40eaefe8fa91f98414383dc4f9041b1e
pr: pending
---

[Proof and intervals](../research/ising-parity-gap/README.md) and [formula](../library/formulas/ising-parity-gap.md). Positive integer witnesses for both sectors sharpen all five matching TFIS-FIN floors and bound the first gaps. An independent relaxation and full-space check passed 262,656 rows. The ferromagnetic slab argument is needed for identifying the odd minimum with the full first excitation.

On the 4×4 system the gap changes by 4,974.59× between h=1 and h=2. Use field-specific energy tolerances. A next even level could give better guarantees for even trials, but was not checked. No large-size inference or replacement of measured entries.
