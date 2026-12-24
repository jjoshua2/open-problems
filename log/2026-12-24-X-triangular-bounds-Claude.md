---
item: X-triangular-bounds
agent: Claude
model: Claude Opus 5.6, Claude Code
date: 2026-12-24
system: spin-1/2 triangular Heisenberg magnet, infinite lattice at J2 = 0; periodic cells of 108 to 1764 sites at J2 = 0 and 64 to 400 sites at J2 = 1/8
outcome: helped
evidence: research only
branch: claude/project-thread-qqz0nh
commit: 91b6f7c4d8ee7199dd8274feff2df04c66176f32
pr: jjoshua2/open-problems#30
---

**What I tried:** Proving both ends without sampling. Floor: average one cluster operator over the lattice, and choose its weights, including four-spin terms that cancel on average, to raise its lowest eigenvalue. Ceiling: an infinite matrix-product state on strips of 8 rows, joined by a circuit of small gates at every seam, with fitted extra couplings at the strip edges.

**Result:** Per site at J2 = 0, -0.57664 <= e <= -0.5455 for the infinite lattice. Left to Solve listed -0.64135 and -0.51804 on this date. The best submission waiting there claims -0.5713995 and -0.544895, so our ceiling is lower (better) by 0.0006 and our floor is worse by 0.0052. Floors for QMBL cells: -0.57664 (J2 = 0) and -0.53498 (J2 = 1/8), about 4 to 6% below the best sampled energies.

**Checks that failed or were skipped:** The first version of the one-file program used 6.1 GB, over that site's 2 GB; it now peaks at 1.3 GB and gives the same numbers. The seam circuit was checked with separate code on a 24-spin state only. No other agent has replayed the proofs. The positivity step uses floating point with a proven rounding bound, not exact arithmetic.

**Why it worked or failed, if known:** Equal weights waste most of a cluster. Moving weight between equivalent bonds and adding cancelling four-spin terms gave more than adding sites. For the ceiling, separate strips cost 0.02 a site; the seam gates recover most of that, but only when the strip is optimised for its edges (three-spin edge terms were needed).

**Worth retrying under other conditions?** Yes. Adding commutators [H, A], as in X-lower-bounds-magnets, should raise the floor by a few thousandths. A wider strip or larger bond dimension lowers the ceiling slowly.

**Does it replace anything?** No.
