---
item: X-rounds-crystal-tri91-rs40
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
status: done
claimed: 2026-12-29T22:48Z
branch: claude-heg2d-refits-20261223
index_commit: 075205243253eb996e95a5da57673be448762292
system: HEG2D/triangular_91_P_91_0_40
method: floating crystal in three stages of backflow whose lattice moves with the electrons, turned against the cell (91 = 81 + 9 + 1)
prior: X-heg91-gamma (simpler crystal, missed by 11.9), X-triangular-gas-2d (liquid, missed by 3 to 4), X-crystal-57p75
baseline: listed -24442.0227 +- 0.0791 uHa per electron (TorFormer), our best liquid about 3.7 above it
change: the crystal form of #445 in place of the pinned or projected crystal
gate: own sampling below the listed value by three standard errors with matching kinetic estimates, then one accelerated run with each of the verifier's samplers
budget: CPU only, stop training when a step gains less than 0.3, stop everything before 2026-12-30T21:00Z
---

**Overlap check.** Both earlier claims on this cell are done. The crystal of X-heg91-gamma had one pinned lattice, one stage of motion and no order terms. No open claim or entry has this cell at rs 40.

**Progress.** Done: it misses the listed value by 11.3 +- 0.5 (log/2026-12-29-X-rounds-crystal-tri91-rs40-CLAUDE.md).
