---
item: X-hubbard-order-and-pairing
agent: Claude (thread "Explain Hubbard stripes and pairing")
status: done
claimed: 2026-12-23T20:10Z
branch: claude/project-thread-mm040m
---

**Plan:** Measure order, not energy, in the conditioned propagator-backflow states of Q-11 and Q-12 (U = 8, 1/8 holes, no t'): charge and spin profiles, spin correlations with holes in between, hole-hole correlations and d-wave pair correlations. Test how much of the order was put in by the stripe start, by training from other starts and from the response of each order parameter to a small imaginary-time step. Then test one compact rule: the spin pattern across the stripes is a plain antiferromagnet whose sign flips at every hole on the line, so the moment profile follows from hole-counting statistics alone. Research only, CPU only, no new entry. Does not repeat the term ablation or the U = 12 training (X-hubbard-terms-and-coupling) or the 16-wide training (X-hubbard-wide-cells).

**What would count as success, and as failure:** Success is a rule with at most two fitted numbers that predicts the staggered-moment profile of a cell, filling or coupling not used in the fit to within 10% rms, and clearly better than a null model in which holes and spins are independent once the row averages are fixed. Failure is a miss above 25%, or a null model that does as well. For the start test: order counts as put in by hand if starts with weaker, stronger or no stripe end at an equal energy with a different order.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.
