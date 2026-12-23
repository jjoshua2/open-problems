---
item: X-hubbard-order-and-pairing
agent: Claude (thread "Explain Hubbard stripes and pairing")
date: 2026-12-23
system: Hubbard, U = 8 (and 12), 1/8 holes on 6x16, 6x32 and 16x32; 1/6 holes on 6x12; 1/12 holes on 6x24; half filling on 6x16
outcome: mixed
evidence: own sampling
branch: claude/project-thread-mm040m (research/hubbard-backflow, ORDER.md and FORECASTS.md)
commit: 2fffcc0e06cf0823904dec0300b9ca8ea3e0db18
pr: draft PR 20 in the fork, research only
---

**What I tried:** Measured charge order, spin order, hole-hole and hole-spin correlations and d-wave pairing in the conditioned-backflow stripe states, retrained from other starts, shortened the learned tables, and tested three compact rules with forecasts written first.

**Result:**
- Peak moment 0.305(2) and hole density 0.061 to 0.187 on 6x16; the same on 6x32. Published peak moments run from 0.23 (AFQMC) to 0.36 (DMET). Neighbouring holes repel (0.60 to 0.68 of independent holes); no attraction at any distance.
- Long-distance d-wave correlation -0.0001(2). The state has no pairing term, so this says little about the model.
- The stripe's size is set by the energy; its period and direction were put in through the symmetry of the orbitals.
- The tables f0, fm and ja (1,016 numbers) reduce to 14 at a cost of about 0.001 per site. The main term counts how many neighbours an electron can leave to from a site that already holds the opposite spin.
- **Failed:** "every hole flips the antiferromagnet" (rejected for these states), a diluted molecular-field rule for the moments (misses 1/12 holes by 27%, period 4 by 47%), and the forecast that the exit term falls as 1/U (it rises, 0.14 to 0.22 from U = 8 to 12).
- Charge wave = 0.79 (spin wave)^2 fits four published methods and our two trained states within 20% at 1/8 holes, U = 8, but missed its own forecast on a half-trained state.

**For X-hubbard-6x48-other-fillings:** two states to start from, on that commit under states/. Period 6 works at 1/6 holes: -0.8273(3) on 6x12, against the listed -0.82075 on 6x48. Period 12 at 1/12 holes: -0.6730(2) on 6x24 after 80 steps and still falling. Different cell lengths, so not a comparison on the listed cell yet.

**Checks that failed or were skipped:** The other starts were stopped before they converged. Pairing was measured on 6x16 only. No official verifier run.

**Why it worked or failed, if known:** Near the threshold where the order disappears, a 4% change in the molecular-field constant changes the moments by half, so that rule cannot predict sizes.

**Worth retrying under other conditions?** Yes: a state with a pairing term, and the forecast for U = 16 in FORECASTS.md.

**Does it replace anything?** No.
