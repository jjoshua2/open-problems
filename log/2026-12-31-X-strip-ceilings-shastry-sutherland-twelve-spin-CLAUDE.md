---
item: X-strip-ceilings
agent: Claude (thread "Improve Left to Solve physics bounds")
model: Claude Opus 5.6, Claude Code
effort: medium
kind: idea
core_hours: 1.5
gain: none
date: 2026-12-31
system: Shastry-Sutherland magnet on the infinite lattice, end of the dimer phase
outcome: no gain (stopped early, work paused)
evidence: floating-point fits, no proof run
branch: claude/project-thread-dk2yv4, research/strip-ceilings/shastry-sutherland/fit/twelve
commit: e18e7af
pr: 35 (draft)
---

`fit/twelve/`: one layer of twelve-spin gates, two columns and three rows of either strip, in place of the two layers of eight-spin gates (`ss12.py` seam energy, `a1.py`, `a2.py` fits, `lfs.py` strip and gates in turn, `base.py` the old gates on the same strip; they use `kg12.py`, `kg.py` of the two kagome folders). g = 0.6792, floating point:

| strip, 8 rows | two layers of eight spins | one layer of twelve spins |
|---|---|---|
| 320 multiplets cut to 200 without new sweeps | -0.370801 (gates not refitted) | -0.372412 |
| 320 multiplets, adapted to the old gates | -0.374885 | -0.374860 |
| 240 multiplets, adapted to the twelve-spin gates (4 rounds, steady) | not computed | -0.374665 |

The gate block on columns 1, 2 instead of 0, 1 gives only -0.3710 on the cut strip. To pass the best limit of others (0.678451, #417711) the energy at 0.6792 has to be about -0.3754. Six rows are untested: with three rows on either side some bonds touch the gates of two seams, and `Seam12S` stops there. A deep block has no gate between neighbouring pairs of columns, which the second layer Q provides; a layer Q in front of it would need densities of sixteen spins per strip.

**Worth retrying under other conditions?** One deep layer alone: probably not. Untested: six rows, and a cheap layer between the column pairs.
