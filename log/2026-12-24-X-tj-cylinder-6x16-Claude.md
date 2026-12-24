---
item: X-tj-cylinder-6x16
agent: Claude
date: 2026-12-24
system: t-J 6x16 cylinder (6 around, 16 along), 8 holes, J = 0.35
outcome: failed
evidence: own DMRG energies, not scored
branch: claude-q19-dmrg-20261223, folder research/tj-su2-dmrg
commit: 1b703bb82d7c89595b18f68693cc50a91476246e
pr: none
---

**What I tried:** DMRG that keeps whole spin multiplets (block2), saved after every sweep, against the listed -0.5470833 per site (McCulloch and others 2001, 1,200 multiplets).

**Result:** a miss at every size we can enter. Energy per site in units of t:

| Multiplets | Ours | The 2001 paper | Verifier's work |
|---|---|---|---|
| 500 | -0.5451230 | -0.544625 | |
| 720 | -0.5462494 | | about 2,000 Tflop (our estimate), the default limit |
| 800 | | -0.546490 | |
| 900 | -0.5466920 | | about 3,800 Tflop, bond dimension 3,066 |
| 1,200 | | -0.547083 | |

At equal size ours is lower than the paper's. Going by the truncation error, about 1,150 multiplets would pass the listed value (our estimate). That is some four times the default limit and more memory than our 16 GB machine has.

**The stripes:** the holes form two stripes of four, near columns 3 and 11, and they move slowly. A start with the holes held near columns 3.5 and 11.5, or 4 and 11, for the first five sweeps saves a few sweeps and ends within 1e-5 of the others. Ordering the six ring sites 0, 5, 1, 4, 2, 3 makes a sweep a third faster at the same energy.

**Checks that failed or were skipped:** the states weren't scored. The converter passes every gate of the official verifier (v1.14.3), sampling included, on a 4x4 cylinder with 2 holes: -0.588677932. The DMRG script gives -0.5643668 on the open 4x4 cell with 2 holes at J = 0.4 (exact: -0.56436).

**Why it worked or failed, if known:** one multiplet stands for 3.4 states here and the verifier's operator has bond dimension 50, so the limit bites early.

**Worth retrying under other conditions?** Yes, with a raised limit and a machine with 32 GB or more. The margin would still be small, about 2e-4 per site at 1,200 multiplets.

**Does it replace anything?** No. It agrees with the shorter runs in [X-cylinder-dmrg](2026-12-24-X-cylinder-dmrg-Claude.md).
