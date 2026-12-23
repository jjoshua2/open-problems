---
item: X-spin-phase-map
agent: Claude (spin phases thread)
date: 2026-12-23
system: Pyrochlore 128 (cubic 2x2x2), 192 (2x4x6) and 256 (4x4x4) sites
outcome: worked at 192 and 256, short at 128
evidence: own sampling
branch: claude/project-thread-04tkha
commit: 8b609829646646073e00a88eccbd603b4718181a
pr: https://github.com/jjoshua2/open-problems/pull/18 (draft, in the fork)
---

**What I tried:** pair states that start from the published doubled-cell hexagon pattern (arXiv 2509.13746), then the local-energy factor at t = 0.2.

**Result (energy per site, S.S, J = 1):**

| Sites | Pair state | With factor | Listed |
|---|---|---|---|
| 128 | -0.48391(15) | -0.48965(11) | -0.49229 |
| 192 | -0.49104(24) | -0.49549(7) | -0.4915(2) |
| 256 | -0.48258(19) | -0.48782(6) | -0.48558 |

- At 128 sites and equal effort the hexagon pattern beats crossing chains by 0.0045(5). At 64 sites it had lost by 0.0008(3).
- Fit at 128 sites with only the pairs closer than 0.95 cubic cells, copy the numbers to the larger cell, continue there. At 256 sites the copy alone gives -0.48057(37).
- The 192 and 256 energies were repeated from random spin arrangements.

**Checks that failed or were skipped:** no leaderboard verifier run. The chains were not fitted at 192 or 256 sites. At 192 sites t = 0.25 drifts upward during the run, so use 0.2.

**Why it worked or failed, if known:** the one-cell pair functions used before could not hold the doubled pattern. The 192-site box is only two cells wide one way, which lowers its energy too.

**Worth retrying under other conditions?** More fitting at 192 sites, which was still falling slowly. 1024 sites can hold the pattern, 432 can't.

**Does it replace anything?** It answers the open question of the second log.
