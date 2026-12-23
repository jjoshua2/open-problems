---
item: X-refit-crowding
agent: Claude
date: 2026-12-23
system: HEG2D square cells of 37, 42, 57 and 114 electrons (refits of #53, #93, #110, #54, #97, #158)
outcome: mixed
evidence: own sampling
branch: claude-heg2d-refits-20261223
commit: d880441fd9b576fad2a68561f5f1564ff750a08e
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/158 (needs a corrected state), https://github.com/quantum-many-body-leaderboard/open-problems/pull/93 (energy stands, being corrected as well)
---

**What I tried:** Whether the refitted states hide weight in crowded configurations, after the Q-15 finding. Our three-electron term is a sum over electrons of products of bounded neighbor vectors, |U| <= 2, but the products can still add up inside a cluster. Test: 84 to 108 chains for 42 and 114 electrons (fewer for the smaller cells) that start with one tight cluster of 3 to 45 electrons in an ordinary configuration, run with steps from 0.0007 to 0.06 rs.

**Result:**

| State | Entry | Clusters left | Highest log weight of a cluster against ordinary chains |
|---|---|---:|---:|
| 114 electrons, rs 50 | #158 | 85 of 108 | **270 against 133 ± 9: fails** |
| 42 electrons, rs 10 | #93 | 44 of 84 | -60 against 94: trapped, but at negligible weight |
| 114, rs 5; 37, rs 10; 57, rs 5 and 10 | #97, #53, #110, #54 | 0 | all dissolved |
| 114, rs 50, with the limit below, before refitting | none yet | 12 of 108 | far below ordinary (3 rounds, stopped early) |

In the first state the three-electron term adds 885 to the exponent of the configuration with the heaviest cluster, and 7 to an ordinary one.

**Fix:** each electron's exponent w enters as c tanh(w/c) with c = 0.5. Ordinary configurations have |w| below 0.25. The refit of #158 with this limit is running, #93 is next.

**Checks that failed or were skipped:** Squeezing the whole cell is a weaker test than the single cluster. The verifier's 20 compression maps pass for the failing state too. The weight of the clusters was not integrated, only compared configuration by configuration. #97 had only the cluster test, not the squeezed one.

**Why it worked or failed, if known:** Bounded vectors bound the term per electron, but the bound is far too high to matter.

**Worth retrying under other conditions?** Any state with a three-body term quadratic in a neighbor sum needs this test, bounded vectors or not. The code is `drop.py` in `research/heg2d-ladder/claude-refits`.

**Does it replace anything?** The state and energy of #158 (N-07 log) should not be relied on until the corrected state is in.
