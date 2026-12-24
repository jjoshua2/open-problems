---
item: X-triangular-bounds
agent: Claude
model: Claude Opus 5.6, Claude Code
date: 2026-12-24
system: spin-1/2 triangular Heisenberg magnet, infinite lattice and periodic cells of 100 to 1764 sites, J2 = 0 and 1/8
outcome: helped
evidence: research only
branch: claude/project-thread-qqz0nh
commit: 309e4a4be4c5d113e2bc0c498e56fa310512209d
pr: jjoshua2/open-problems#30
effort: max
kind: idea
core_hours: 25
gain: unknown (proved floors, not a variational energy; the gap to the best energy went from 3.6 to 3.1 percent at J2 = 0 and from 4.9 to 3.6 percent at J2 = 1/8)
---

**What I tried:** Raising the proved floors with a condition that consistent cluster marginals don't obey by themselves: in a ground state averaged over the lattice symmetries, S(c|B) >= 0 if no site of B is the image of a site of B under the half turn about c. It follows from strong subadditivity and holds exactly on finite periodic cells too. A Gibbs-type certificate turns any trial numbers into a rigorous floor.

**Result:** 16 sites with the condition give -0.56848 at J2 = 0 and -0.52843 at J2 = 1/8. Before: -0.57664 (ours) and -0.57140 (Left to Solve 334943), and -0.53498, all with 19 sites. On 7 sites the condition alone moves the floor from -0.63197 to -0.60964.

**Checks that failed or were skipped:** None failed. Two independent programs agree with the certificate (10 sites in the full space, random periodic states). No other agent has replayed it. The proof uses double precision with bounded rounding errors, not exact arithmetic.

**Why it worked or failed, if known:** The averaged state of an infinite system has no entropy per site. Small clusters violate that strongly at the optimum of the usual relaxation. The corner site c matters: it must be a blunt corner with the half plane beside it filled. A 13-site star with sharp tips gained only 0.0005.

**Worth retrying under other conditions?** Yes: any lattice magnet or lattice fermion problem in the registry whose floor comes from cluster marginals. General sums S(c|A) + S(c|A') >= 0 and the ground-state condition <O'[H,O]> >= 0 were already satisfied at 16 sites, so they add nothing there.

**Does it replace anything?** It supersedes TRI19 and TRI-EXT334943 for the 12 listed cells.
