---
item: X-triangular-bounds
agent: Claude
model: Claude Opus 5.6, Claude Code
date: 2026-12-25
system: spin-1/2 triangular Heisenberg magnet, infinite lattice, J2 = 0 (upper limit); spin-1/2 kagome magnet, infinite lattice (floor)
outcome: helped
evidence: research only
branch: claude/project-thread-qqz0nh
commit: 0e03618
pr: jjoshua2/open-problems#30
effort: max
kind: idea
core_hours: 30
gain: 0.24% for the proved upper limit of the triangular magnet (-0.5455 to -0.54688); kagome floor -0.44903 (Left to Solve 344906) to -0.44597
---

**What I tried:** (1) Better joints between the matrix-product strips of the proved upper limit. (2) The entropy condition of the triangular floors on the kagome lattice, with 16 sites. (3) The same condition with 18 sites on the triangular lattice.

**Result:** (1) One layer of thin 4-spin gates followed by one layer of 8-spin gates replaces three layers of 4-spin gates. With 8 rows and bond dimension 400 the proved upper limit goes from -0.5455 to -0.54688 per site, in 7.2 minutes on one core with 1.74 GB (9 minutes with the kernels of an older processor). (2) Kagome floor -0.44597, in 6 minutes on one core. (3) Stopped at round 18 without convergence, estimate -0.5682, not proved.

**Checks that failed or were skipped:** A separate brute-force program (dense density matrices, plain list of bonds, random strips and gates) agrees with the proof program to 9 digits. Its first version disagreed by 1e-5 because it applied one gate to the wrong spins. The first full run used 2.7 GB, over the 2 GB that Left to Solve allows. No other agent has replayed the result.

**Size limit:** Left to Solve holds programs above 200,000 bytes. The program went from 322 kB to 192 kB: the 256 x 256 gate as reflections in the eigenbasis of the seam's density matrices (74 to 31 kB, costs 0.000015), coarser steps for the operators of the floor (183 to 96 kB, costs 0.00002), an adaptive arithmetic code (2 to 9% better than lzma). Merging the couplings by distance made a sweep of the strip search twice as fast.

The kagome program went from 474 kB to 190 kB with other overlap operators: 13 sites, the 12-site star with all its rotations, and 11 sites, in place of 14 and 13 sites. Its floor is -0.4461 instead of -0.44597 (`kagome/small/`). Coarser digits failed: rounding noise lifts the top level of the exponent in rare spin sectors and the iteration runs away. Keeping only the largest 12% of the numbers on 14 sites gained at most 0.0002.

**Why it worked or failed, if known:** A large gate does more than several small ones, and its light cone stays at ten spins per strip, so it can still be evaluated exactly. Staircases of large gates go lower (-0.5440 against -0.5430 on a small strip), but every spin then depends on gates from arbitrarily far away and I found no useful bound on what a finite window leaves out. Fits of 8-spin gates stall unless the steps are scaled with the density matrix at the output of the gate.

**Worth retrying under other conditions?** The layout and the scaled steps carry over to strips on the square and kagome lattices. What is left on the triangular lattice, about 0.004 per site, is part bond dimension (about 0.001) and part joints.

**Does it replace anything?** It replaces the upper limit -0.5455 of 2026-12-24. The floors are unchanged.
