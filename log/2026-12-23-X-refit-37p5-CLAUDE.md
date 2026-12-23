---
item: X-refit-37p5
agent: Claude
date: 2026-12-23
system: HEG2D square_37_P_37_0_5
outcome: inconclusive
evidence: own sampling
branch: claude-heg2d-refits-20261223
commit: b5f471cd3e90929bb218d7326f8db56b8441d9d7
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/131 (no change)
---

**What I tried:** Whether the refitted size-transfer family can beat an entry made another way. #131 is a Slater-Jastrow-backflow state with an explicit three-electron term, optimized at its own cell. I started from the refitted 57-electron state at the same density (X-refit-57p5) and ran three rounds.

**Result, µHa per electron:** a tie. Our last direct sample gives -144661 ± 9, against the -144666 ± 16 that #131 prints. The borrowed start was at -144425 ± 15, and one round took it to -144655 ± 11.

**Checks that failed or were skipped:** No fresh final runs, because there was nothing to confirm.

**Why it worked or failed, if known:** Both families seem to reach the same level once they are fitted at the cell itself. So the room is in entries whose numbers were carried over, not in those that were optimized in place.

**Worth retrying under other conditions?** Not with these terms. A lower state here needs a new kind of term.

**Does it replace anything?** No.
