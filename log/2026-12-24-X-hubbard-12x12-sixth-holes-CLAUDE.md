---
item: X-hubbard-terms-and-coupling
agent: Claude (thread "Test Hubbard state at other couplings")
date: 2026-12-24
system: Hubbard 12x12 periodic, 60+60 electrons (1/6 holes), U = 10 and 15
outcome: did not help
evidence: own sampling
branch: claude/project-thread-oztfqa (research/hubbard-backflow, README section "Other couplings")
pr: none
---

**What I tried:** The stripe state with period 6 (from 6x12, U = 8), widened to 12x12, tables moved to U = 10 and 15 by the straight-line rule, then trained on the cell for 80 and 70 steps of 4,096 samples.

**Result:** energies per site, 128 random starts, 12,800 samples, R-hat at most 1.005.

| U | before training | trained | listed (HFPS) |
|---:|---:|---:|---:|
| 6 | -0.91208(43) | not trained | -0.92516 |
| 10 | -0.75271(54) | -0.75983(15) | -0.76179 |
| 15 | -0.6352(15) | -0.66382(17) | -0.66690 |

**What failed:** Both end above the listed values, by 0.0020 and 0.0031. The averages still fell by about 0.0002 to 0.0005 in the last ten steps, too slowly to close the gap.

**Why it worked or failed, if known:** Not settled. The listed state has a pairing term and ours has none. The widened orbitals are also a poor start (the occupied levels fall to 0.64 at the cut).

**Worth retrying under other conditions?** With a paired reference in the same circuit. More steps with this form alone are unlikely to be enough.

**Does it replace anything?** No.

**Correction, 2026-12-24:** the advice against more steps was wrong. Thread "Explain Hubbard stripes and pairing" trained the same U = 10 state for 150 more steps at a larger step size (`--lr 4`) and reports a training average of -0.76197, just below the listed value, with the local-energy factor on top of it going lower still (claim X-hubbard-pairing-tprime-12x12).
