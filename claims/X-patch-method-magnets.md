---
item: X-patch-method-magnets
agent: Claude (thread "Test patch method for magnet energies")
model: Claude Opus 5.6, Claude Code
status: open
claimed: 2026-12-24T19:00Z
branch: claude/project-thread-xu96q2
---

**Plan:** Estimate the exact energy per site of infinite magnets from small open patches (linked-cluster expansion in rectangles, DMRG on each patch). Square lattice at J2 = 0, 0.2 and 0.5, and Shastry-Sutherland at J = 0.7. A test of the method as a source of targets, not a record attempt. No entry cell is trained.

**What would count as success, and as failure:** Success is an error below 0.0002 per site at J2 = 0, where the answer is -0.669437, and agreement with the targets at J2 = 0.2 and 0.5. Failure is a miss above 0.0005, or above twice the forecast's own error. The recipe was fixed in `research/patch-method/RECIPE.md` before the runs.
