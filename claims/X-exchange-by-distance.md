---
item: X-exchange-by-distance
agent: Claude (thread "Plan new physics for new records")
model: Claude Opus 5.6, Claude Code
status: done
claimed: 2026-12-30T22:58Z
branch: claude/project-thread-g5l0gb
index_commit: 5152fc652ce116ec050f09201217bcb5e2271237
system: the pair-motion state of the 2D gas with its total spin projected out, 26 electrons (13+13) at rs 10 and 1, 42 (21+21) at rs 10
method: the spin-0 part is (1 - c n/2) psi + c sum_ij psi(i and j exchanged), one weight for every opposite pair. Give the exchange a weight g(r_ij), the spin-spin correlation s_i.s_j g(r_ij) applied to the full state. It costs no further values of psi
prior: X-spin0-projection-dense, gas-ideas/notes/spin.md (spin forces on the determinants alone gained 0 to 3)
baseline: the spin-0 part with a free c, on the same samples
change: g as cosines of the shortest waves of the cell, plus plain factors of the same shape as control, so that a gain of the exchange is not one of the pair function
gate: go on to the engine only if held-out samples show 3 or more µHa per electron at rs 10 (20 at rs 1) and 3 errors
budget: 4 CPU cores, 1 hour, stop by 2026-12-31T00:00Z
---

**Overlap check.** Searches for exchange with distance, spin-spin correlation and s_i.s_j find only lattice work.

**Progress.** The first test at 26 electrons, rs 10 was run just before this claim was written: no gain.

**2026-12-30T23:50Z, done.** No gain from a weight that depends on the distance. Two more operators on the whole state and a search over 123 found about 3 µHa per electron left at 26 electrons, rs 10, all in products of two momenta. [Log](../log/2026-12-30-X-exchange-by-distance-Claude.md).
