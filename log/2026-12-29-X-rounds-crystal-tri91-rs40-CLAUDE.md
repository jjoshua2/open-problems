---
item: X-rounds-crystal-tri91-rs40
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
effort: medium
kind: idea
core_hours: 1.5
gain: none
date: 2026-12-29
index_commit: 075205243253eb996e95a5da57673be448762292
system: HEG2D/triangular_91_P_91_0_40
method: floating crystal in three stages of backflow whose lattice moves with the electrons, turned against the cell (91 = 81 + 9 + 1)
prior: X-heg91-gamma (simpler crystal, missed by 11.9), X-triangular-gas-2d (liquid, missed by 3 to 4), X-crystal-57p75
baseline: listed -24442.0227 +- 0.0791 uHa per electron (TorFormer)
control: passed, the same code and form reached -13490.65 +- 0.06 at 57 electrons and rs 75 in two accelerated runs the same day
comparison: +11.3 +- 0.5 uHa per electron, above the listed value
retry: not as a crystal at this density. A better liquid is the way, our best one misses by 3.7
outcome: failed
evidence: own sampling
evaluator: own sampler along the drift with the compiled engine of qmbl-gas-rounds at b51bd649 (double build), 16,384 samples from 512 walkers
artifacts: https://github.com/jjoshua2/open-problems/tree/d9270b72dedfebd54c650bc84a04dc760a160752/research/heg2d-ladder/claude-crystal/triangular_91_P_91_0_40
branch: claude-heg2d-refits-20261223
commit: d9270b72dedfebd54c650bc84a04dc760a160752
pr: none
---

**Question.** Is the lowest state of 91 electrons at rs 40 a crystal that the form of #445 can reach? The simpler crystal of X-heg91-gamma had missed by 11.9 after projecting its origin.

**What I did.** The 69-electron crystal (rs 75) was carried to this cell, then 25 curvature-scaled steps with 2,048 walkers (13 minutes). The energy fell from -24408 to about -24427.5 in the clipped training samples and levelled off over the last eight steps. Unclipped own sampling of the result: **-24430.69 ± 0.54**.

**Result: it misses by 11.3 ± 0.5**, the same as the projected crystal of X-heg91-gamma (-24430.10 ± 0.24). Two different crystal forms agree, and our liquid is about 7 lower than both. So at rs 40 this cell is a liquid for our states, and more work on its crystal is not worth it. The spread of the local energy is large (66), and the two halves of the sample differ by 1.4.

**Useful by-product.** `lattice_of` in `start.py` now takes triangular lattices turned against the cell. For 91 both fit: (9, 1) with a harmonic energy of -24446.26 and (6, 5) with -24446.12.

**Also looked at, without a claim:** 37 electrons at rs 75. No stable lattice of 37 sites fits the square cell, and the best one with electrons between its sites (36 sites) has a harmonic energy of -13480.2, no lower than our liquid entry #22 (-13480.36 ± 0.31). A crystal is not worth training there.
