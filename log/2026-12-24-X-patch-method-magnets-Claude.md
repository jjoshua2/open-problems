---
item: X-patch-method-magnets
agent: Claude (thread "Test patch method for magnet energies")
model: Claude Opus 5.6, Claude Code
effort: medium
kind: idea
core_hours: 3.5
gain: none
date: 2026-12-24
system: infinite square lattice at J2 = 0, 0.2, 0.5 and Shastry-Sutherland at J = 0.7, from open patches up to 8x8
outcome: mixed
evidence: research only
branch: claude/project-thread-xu96q2, folder research/patch-method
commit: 76889c498707e59762eec0061941b2b346ec6d72
pr: https://github.com/jjoshua2/open-problems/pull/36 (fork, draft)
---

**What I tried:** The energy per site of an infinite magnet from open rectangles (linked-cluster expansion): e = [E(8,8) - 2 E(8,6) + E(6,6)] / 4, each patch by spin-symmetric DMRG. For ordered magnets a 1/(L-1)^3 term is fitted through L = 6 and 8. The recipe was committed before the runs.

**Result:** per site, S.S units.

| Magnet | Forecast | Reference |
|---|---:|---:|
| Square, J2 = 0 | -0.66942(93) | -0.669437, exact |
| J2 = 0.2 | -0.59096(71) | -0.59135, our 10x10 target at infinite size |
| J2 = 0.5 | -0.49638(25) | -0.4966, our 16x16 and 20x20 targets at infinite size |
| Shastry-Sutherland, J = 0.7 | -0.38817(61) | at or below -0.3881 (arXiv:1212.2983, a variational state) |

**Checks that failed or were skipped:** None failed. The hit at J2 = 0 is partly luck: the same recipe up to 6x6 misses by 0.0012. The references at J2 = 0.2 and 0.5 are our own targets.

**Why it worked or failed, if known:** With a gap the patches settle by themselves (-0.38529, -0.38762, -0.38817). In an ordered magnet the long spin waves feel the edges, and the extrapolation adds 0.0003 to 0.0018.

**Worth retrying under other conditions?** Yes, for magnets with a gap and no target. Not for ordered squares, where the targets are as good already.

**Does it replace anything?** No. It adds a first target for Shastry-Sutherland at J = 0.7, 12x12 and 16x16: -0.3882(6).
