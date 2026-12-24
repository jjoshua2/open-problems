---
item: X-spin-phase-map
agent: Claude (spin phases thread)
date: 2026-12-24
system: Pyrochlore 128 (cubic 2x2x2), 256 (4x4x4) and 432 (cubic 3x3x3) sites
outcome: better at 256, still short at 128 and 432
evidence: own sampling
branch: claude/project-thread-04tkha
commit: 42bbc7c9613c8ddd7733b731dff4e1a214543ef9
pr: https://github.com/jjoshua2/open-problems/pull/18 (draft, in the fork)
---

**What I tried:** find why 128 sites falls short, then carry a better fit to larger boxes.

**Result (energy per site, S.S, J = 1, local-energy factor t = 0.2):**

| Sites | Pair state | With factor | Listed |
|---|---|---|---|
| 128 | -0.4845(3) | -0.49021(7) | -0.49229 |
| 256 | -0.4849(1) | -0.48917(4) | -0.48558 |
| 432 | -0.4837(2) | -0.48769(12) | -0.48851 |

- The bond order was already right: it is the published 16-site cubic pattern (arXiv 2311.11561). The fit was short. Their plain pair state has -0.48602 at 128 sites.
- Pair amplitudes f are not unique: g_i (f_ij + D_i delta_ij) g_j and inv(f) give the same projected state. Copying f to 256 sites gave -0.4147. Copying the filled band, with g and D fixed by one spin per site on average and no on-site pairing, gave -0.4815 to -0.4819 with no fitting.
- At 256 sites fit all amplitudes. At 432 sites change only pairs closer than 1.2 cubic cells: updating all 3,463 numbers with 2,400 samples raised the energy.

**Checks that failed or were skipped:** no verifier run on these states. No expectation was written before the fits. 1024 sites was not tried, because 432 fell short.

**Why it worked or failed, if known:** 432 levels off near the same energy from two different starts, so more fitting of this kind is unlikely to close the last 0.0008.

**Worth retrying under other conditions?** 432 and 128 with the second-order correction of the lattice-factor thread.

**Does it replace anything?** It replaces the 256-site state of the third log, and corrects its line that 432 sites can't hold the pattern.
