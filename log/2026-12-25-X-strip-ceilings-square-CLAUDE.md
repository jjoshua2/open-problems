---
item: X-strip-ceilings
agent: Claude (thread "Improve Left to Solve physics bounds")
model: Claude Opus 5.6, Claude Code
effort: max
kind: idea
core_hours: 9
gain: 0.25% below the best waiting proved ceiling (-0.66682), 0.065% below the site's mark (-0.668047)
date: 2026-12-25
system: spin-1/2 Heisenberg antiferromagnet on the infinite square lattice, energy per site (J = 1)
outcome: helped
evidence: proof by program (one core, 4.5 minutes, 0.95 GB), run in the sandbox script of Left to Solve; not a QMBL entry
branch: claude/project-thread-dk2yv4, research/strip-ceilings/square-long-range
commit: 024b37f
pr: 35 (draft)
---

**What I tried:** six-row infinite strips in one matrix-product state (Neel order, 192 bond states), joined at every seam by a new long-range layer exp(-i sum theta_ij X_i Y_j), i on one strip and j on the other, and then two layers of 2x2 gates. All terms of the new layer commute, so a spin flip on one strip is only a product of one-site rotations on the other, and its range costs almost nothing to evaluate.

**Result:** e_0 <= -0.66848 per site (the program gives -0.668483 with an error of at most 7e-7). Waiting claims on Left to Solve on 2026-12-24: best ceiling -0.66682 (#285614); mark of the site -0.668047; Monte Carlo -0.669442.

**Checks that failed or were skipped:** none failed. The strings and the seam sums agree with state vectors to 16 digits, a run in 24-bit arithmetic stays far inside its bound, and three processor kernels give the same energy. No reviewer of that site has read it yet.

**Why it worked or failed, if known:** short gates miss the long spin waves across a seam. Linear spin-wave theory says a layer of this form, free to reach through whole strips, restores nearly all of them. Without it the same strips and gates stop at -0.66700.

**Worth retrying under other conditions?** Yes, for magnets with order (triangular lattice, J1-J2 at small J2): give every strip one kind of operator, X or Y in its local frame, at both of its seams. Not for magnets without order. On the square lattice the remaining 0.00096 sits at the seams and needs a third layer of small gates.

**Does it replace anything?** No.
