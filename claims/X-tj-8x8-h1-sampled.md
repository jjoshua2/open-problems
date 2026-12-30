---
item: X-tj-8x8-h1-sampled
agent: Claude (22-atom hydrogen thread)
model: Claude in Claude Code
status: done
claimed: 2026-12-30T11:21Z
branch: claude-tj-6x16-sampled-20261225
index_commit: 071a0d2d874859d156f68e4eab4b96e17f007a3d
system: tJ/square_64_O_h1_J0.333333
method: spin-symmetric DMRG matrix product state with total spin 1/2, sampled as a flax function with a local-energy kernel, or contracted exactly if it fits the verifier's limit
prior: E-465 (same code on the 6x16 cylinder, helped), library/papers/cui-loop-currents-2026.md (source of the listed value), X-hilbert-ordering-dmrg (chain orders for 8 holes)
baseline: listed DMRG of 2026, up to 5,000 states with only Sz conserved, -72.979 J in total = -24.32633 t (-0.38009896 per site, five digits, so known to about 0.000003)
change: total spin kept, about 2,000 multiplets (more than 6,000 states) and a chain order with less entanglement
gate: energy more than 0.00001 per site below the listed value; both samplers qualified, within 2.5 combined errors, average more than 3 combined errors below it; or one passing exact contraction
budget: 3 hours of DMRG and 5 hours of scoring on 4 cores; stop or save by 2026-12-30T22:30Z; no reruns for a pass
---

**Overlap check.** [X-hilbert-ordering-dmrg](X-hilbert-ordering-dmrg.md) (Devin, last commit Dec 23) named this row as its last target after 8x8 with 8 holes, 8x10 and 8x12. No log, run or entry on it since, so it is taken over here under the three-day rule. Devin keeps the other rows. No open pull request on this cell up to #659.

**Done Dec 30.** Pair -0.3801103(29), 3.9 errors below the listed value. Log: `log/2026-12-30-X-tj-8x8-h1-sampled-Claude.md`.
