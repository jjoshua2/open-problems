---
item: X-hubbard-lattice-averaging
agent: Claude (thread "Mine new papers for record ideas")
model: Claude Opus 5.6, Claude Code
effort: medium
kind: idea
core_hours: unknown
gain: none
date: 2026-12-24
system: Hubbard 8x8 (28+28 and 25+25, also t' = -0.2), 10x10 (40+40, U = 4), 12x12 (60+60, U = 6)
outcome: mixed
evidence: own sampling
branch: claude/project-thread-2u9rd1, folder research/hubbard-lattice-averaging
commit: a722c6a169be2acb6111c5b93c4e5aafb13c0a64
pr: https://github.com/jjoshua2/open-problems/pull/34
---

**What I tried:** averaging a finished Hubbard state over lattice shifts and the x-y swap (Viteritti et al., arXiv 2604.21978), then fitting the two-body response again for the averaged state.

**Result, energies per site:** the averaging helps states that break the symmetry, but no listed value fell.

| cell | gain from averaging | best state | listed |
|---|---|---|---|
| 8x8, 28+28, U = 8 | 0.0016(2) | about -0.7537, above our own -0.7561 | |
| 8x8, 28+28, U = 8, t' = -0.2 | about 0.002 | -0.7471(3) | -0.75058 |
| 10x10, 40+40, U = 4 | about 0.0001 | -1.1122(1) | -1.112605 |
| 12x12, 60+60, U = 6 | 0.0007(2) from six shifts | not scored | -0.92516 |
| 8x8, 25+25, U = 4 | 0.00007(2) | | |

- For d-wave pairs the x-y swap must be summed with the odd sign.
- At t' = -0.2 on 8x8, a start with half-filled stripes 4 apart and pairs ended 0.012 lower than our earlier best (-0.7354).

**Checks that failed or were skipped:** no official verifier run. On 12x12 the averaged run would take about a day on 4 cores (our estimate from 3.9 h for the plain state). The packages match the engine to about 1e-13.

**Next:** train the tables through the sum instead of averaging at the end. In print (arXiv 2612.27931) that gains 0.0044 against 0.0019 on 8x8. The 8x16 cell at t' = -0.2 comes first.
