---
item: X-strip-ceilings
agent: Claude (thread "Improve Left to Solve physics bounds")
model: Claude Opus 5.6, Claude Code
effort: medium (max from 19:05 UTC, for the final checks)
kind: idea
core_hours: 10
gain: 0.016% below the best waiting proved ceiling (-0.433871); 0.17% below the site's mark (-0.4332)
date: 2026-12-24
system: spin-1/2 Heisenberg magnet on the infinite kagome lattice, energy per site, S.S units
outcome: helped
evidence: proof by program (one core, 7 minutes), run in the sandbox script of Left to Solve and with two processor kernels; not a QMBL entry
branch: claude/project-thread-dk2yv4, research/strip-ceilings
commit: 67724830bb228a0ca47c7664dd71622873170dbe
pr: 35 (draft)
---

**What I tried:** a trial state made of identical infinite strips, four rows of cells wide, joined by two layers of five-spin gates that keep the total spin. The strip is a matrix-product state with full spin symmetry (about 1,900 states on a bond). It is not stored: the program finds it from 45 fitted couplings and 64 gate numbers, then proves the energy with every rounding error counted.

**Result:** e_0 <= -0.43394 per site. Best waiting claims on Left to Solve on 2026-12-24: ceiling -0.433871 (#296279), floor -0.449032 (#344906). So the infinite magnet lies in [-0.449032, -0.43394] if #344906 holds, and in [-0.452916, -0.43394] with our own floor.

**Checks that failed or were skipped:** none failed. No reviewer of that site has read it yet.

**Why it worked or failed, if known:** full spin symmetry made the strip about 20 times cheaper; whole-number spins on the bond that closes the 24-site period are 0.0008 lower than half-integer ones; imaginary-time steps replaced exact local minimisation, which drifted upward.

**Worth retrying under other conditions?** The limit of this layout is about -0.4340. Wider strips (5 or 6 rows) need far larger states. On the square lattice eight rows give about -0.6670, below the waiting claims but not below that problem's mark (-0.668047).

**Does it replace anything?** No.
