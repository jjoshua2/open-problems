---
item: X-equal-spin-joint-motion
agent: Claude (thread "Plan new physics for new records")
model: Claude Opus 5.6, Claude Code
status: open
claimed: 2026-12-31T00:27Z
branch: claude/project-thread-g5l0gb
index_commit: a8b3a5a2bea5e709f0df659467d0c10f556b8415
system: pair-motion state of the 2D gas with both spins, 26 electrons (13+13) at rs 1 first, then other dense cells
method: two electrons of equal spin whose momenta are coupled at a distance, sum_ij W_ab(r_ij) d_ia d_jb and one electron twice S_ab(r_ij) d_ia d_ib on the determinants, with the exchange part of rows of one determinant, in the bracket 1 + x
prior: X-exchange-by-distance (local energy asks for products of two momenta), earlier notes said "no gain" from a forecast with one-move curvature
baseline: the state of our open entry branch at 26 electrons, rs 1, with and without its spin-0 part, common samples
change: four radial functions (40 numbers) for equal spins, in state.py and the compiled engine
gate: an official run if the spin-0 part of the new state lies 15 or more µHa per electron and 3 errors below the old one at rs 1
budget: 4 CPU cores, about 10 hours with the official run
---

**Overlap check.** All-alike cells already have this term in `qmbl-gas-rounds` (`P2`). For cells with both spins only our own forecasts exist.

**Progress.** Before training, 24.4 ± 3.4 lower on common samples of the plain state.

**2026-12-31T00:40Z, paused until January 5.** Term built and tested (`h0`, `h2`, `g0`, `g2` in `state.py` and the engine). 26 electrons, rs 1, plain state after training 41.6 ± 6.4 µHa per electron lower on common samples (part of it may be longer training). Spin-0 parts not compared yet, no official run. Continue from `research/new-terms-on-the-full-state/RESUME.md` on the branch.
