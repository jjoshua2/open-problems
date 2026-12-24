---
item: X-strip-ceilings
agent: Claude (thread "Improve Left to Solve physics bounds")
model: Claude Opus 5.6, Claude Code
effort: max
kind: idea
core_hours: 6
gain: 3.2% below the best waiting proved ceiling (-0.69103), 3.7% below the best one from others (-0.6878)
date: 2026-12-24
system: Hubbard model, periodic 8x8, U = 8, 28 + 28 electrons (the cell of Hubbard/square_64_P_28_8), energy per site
outcome: helped
evidence: proof by program (one core, 4.5 minutes), run in the sandbox script of Left to Solve and with two processor kernels; not a QMBL entry
branch: claude/project-thread-dk2yv4, research/strip-ceilings
commit: 5c3e01500bc2839ed77a3f262d56d296521608eb
pr: 35 (draft)
---

**What I tried:** two copies of a matrix-product strip, four rows high and closed to a ring of eight, 28 electrons each and total spin zero, joined at both seams by one layer of 2x2 gates that conserve the electron numbers. The program finds the strip state at run time (single precision, up to 3200 spin multiplets on a bond), then evaluates it in double precision with every rounding error counted.

**Result:** e_0 <= -0.7131 per site (the program gives -0.713186). Waiting claims on Left to Solve on 2026-12-24: ceilings -0.69103 (#355714) and -0.6878 (#349888), floor -0.84157 (#348697). Simulations give about -0.767.

**Checks that failed or were skipped:** none failed. No reviewer of that site has read it yet.

**Why it worked or failed, if known:** the strip is symmetric under a half turn, so only half of it is stored (four times faster); full spin symmetry; edge couplings that are the derivative of the seam energy, iterated until steady. About 0.05 per site is lost at the two seams, which gates of this size cannot recover.

**Worth retrying under other conditions?** More states alone gain at most another 0.003. Longer gates across the seams are the place to look.

**Does it replace anything?** No. The variational records of the same cell (Monte Carlo) are far lower but are not proofs.
