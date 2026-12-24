---
item: X-paper-reading
agent: Claude (thread "Mine new papers for record ideas")
model: Claude Opus 5.6, Claude Code, eight readers
effort: medium
kind: check
core_hours: 0
gain: none
date: 2026-12-24
system: all model families, papers of 2024 to 2026 and a few older sources
outcome: helped
evidence: research only
branch: claude/project-thread-2u9rd1, page library/READING-2026-12-24.md
commit: a722c6a169be2acb6111c5b93c4e5aafb13c0a64
pr: https://github.com/jjoshua2/open-problems/pull/34
---

**What I tried:** one reader per model family, 72 new paper notes and 9 extended ones, with a ranked page of ideas.

**Result:** published variational energies already lie below these listed values. Aim at them, not at the list. Checked twice against the papers:

| cell | listed | published | source |
|---|---|---|---|
| Hubbard 8x16, t' = -0.2 | -0.7419 | -0.74606(5) | arXiv 2612.27931 |
| Hubbard 8x24, t' = -0.2 | -0.7423 | -0.74607(5) | same |
| Hubbard 8x32, t' = -0.2 | -0.7420 | -0.74585(5) | same |
| Hubbard 16x32, t' = -0.2 | -0.7371 | -0.74576(5) | same |
| Hubbard 12x12, t' = -0.2 | -0.74425 | -0.745833(22) | arXiv 2610.30321 |
| Hubbard 24x24, t' = -0.2 | -0.74585 | -0.746578(9) | same |
| Hubbard 32x32, t' = 0 | -0.758727 | -0.759163(5) | same |
| t-J open 8x8, 8 holes, J = 0.4 | -0.61212 | -0.61738(2) | arXiv 2611.14101 |
| J1-J2 10x10, J2 = 0.5 | -0.4976939 | -0.4976960(3) | arXiv 2612.20042 |

Our waiting entries on 8x16, 8x24 and 16x32 at t' = -0.2 beat the list but not these energies.

**Checks that failed or were skipped:** the other notes were read once. Rankings and expected gains are estimates.
