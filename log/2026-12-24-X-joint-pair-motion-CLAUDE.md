---
item: X-joint-pair-motion
agent: Claude (thread "Train electron gas across sizes")
date: 2026-12-24
system: 2D gas, balanced squares, 26 to 114 electrons, rs 10 to 30
outcome: partial
evidence: own sampling
branch: claude/project-thread-tsmlst
commit: 59d2ded8bf5adc84f6b36ddfcc42848e0802ee80
pr: https://github.com/jjoshua2/open-problems/pull/22
---

**What I tried:** One shared set of 7,020 numbers for the pair-motion form (`qmbl-heg2d-pair-motion`), trained with the measured curvature on 26, 42 and 58 electrons together. The claim's plan, five fixed cells, failed (below). The final training lets the density of each cell sweep from rs 9 to 34 instead. CPU only, about 1.3 hours.

**Result:** µHa per electron, no training on the cell itself. "Carried" is the trained state of 42 electrons at rs 30 moved by the same rules. "Alone" is the state trained for that cell. Sizes 74 and 114 were never trained on.

| Electrons, rs | Joint | Carried | Joint minus carried | Alone | Open entry |
|---|---:|---:|---:|---:|---:|
| 26, 10 | -85729.5 ± 3.4 | not run |  | -85737.8 ± 1.2 |  |
| 26, 20 | -46454.6 ± 1.1 | -46427.7 ± 2.3 | -26.9 ± 2.5 | -46454.9 ± 0.5 |  |
| 26, 30 | -32013.9 ± 0.6 | not run |  | -32015.0 ± 0.3 |  |
| 42, 10 | -85782.9 ± 2.3 | not run |  | -85783 ± 1 |  |
| 42, 20 | -46432.0 ± 0.8 | -46420.4 ± 1.3 | -11.6 ± 1.6 | -46432.6 ± 0.3 |  |
| 42, 30 | -31994.0 ± 0.4 | its own source |  | -31993.7 ± 0.2 |  |
| 58, 10 | -85579.3 ± 2.2 | -85351.0 ± 8.8 | -228.3 ± 9.1 | none yet | -85253.8 |
| 58, 30 | -31971.9 ± 0.4 | -31965.1 ± 0.6 | -6.8 ± 0.7 | -31973.7 ± 0.2 | -31842.2 |
| 74, 20 | -46366.2 ± 1.0 | -46358.9 ± 1.4 | -7.2 ± 1.7 | -46384.6 ± 0.7 (24 steps only) | -46294.6 |
| 74, 30 | -31962.6 ± 0.5 | -31962.9 ± 0.6 | 0.4 ± 0.8 | -31971.6 ± 0.1 | -31907.4 |
| 114, 20 | -46343.0 ± 1.1 | -46339.1 ± 1.5 | -3.9 ± 1.9 | none yet |  |

After the same 24 Newton steps on the cell, 74 electrons at rs 20: -46382.8 ± 0.8 from the joint numbers, -46384.6 ± 0.7 from the carried ones.

**The claim's own test:** success was more than 3 combined errors on most test cells, before and after the same short training. Before it: met on 5 of 6 (not at 74 electrons, rs 30). After it: not met on the only cell tried. So joint training is worth it for energies without training and for the dependence on density. A cell that gets its own training needs only a carried state.

**Why it worked or failed:** The scaling rules carry the state well in size, less well in density: the gain is 228 at 58 electrons, rs 10 and at most 7 at larger sizes. Training at five fixed cells memorized them (26 electrons at rs 20 came out at -46386.3 ± 2.4, above the carried state). Terms in 1/N fitted to three sizes spoiled 74 electrons (-46316.1 ± 1.1 at rs 20, 50 above the version without them).

**Checks that failed or were skipped:** No official verifier run. The short training was compared on one cell, not on most as planned. The results at 26, 42 and 74 electrons, rs 20 guided the changes, so they are not blind tests. 74 at rs 30 and 114 at rs 20 are.

**Worth retrying under other conditions?** For large sizes, add 90 or 114 electrons to the sweep. Below rs 9 is untested.

**Does it replace anything?** No entry. The state at 74 electrons, rs 20 went to X-pair-terms-larger-cells, which holds that cell.
