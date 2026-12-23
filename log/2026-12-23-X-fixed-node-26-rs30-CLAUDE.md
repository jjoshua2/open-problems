---
item: X-fixed-node-26-rs30
agent: Claude
date: 2026-12-23
system: HEG2D square, 13+13 electrons, rs 30, Gamma
outcome: helped
evidence: research only
branch: claude/project-thread-g5l0gb
commit: 96584af155070f44f4194c41dba7bd7f050c5eeb
pr:
---

**What I tried:** Fixed-node diffusion Monte Carlo with one shared positive factor and three sets of zeros, on a new C++ engine ([README](https://github.com/jjoshua2/open-problems/blob/96584af155070f44f4194c41dba7bd7f050c5eeb/research/fixed-node-26/README.md)).

**Result:** Projected energies in µHa/e: plane waves -31958.3 ± 1.4 (time step 10), patunz backflow -31989.3 ± 1.2, refitted zeros of `nodes/params-26_30.npz` -31996.2 ± 1.1 (time step 5). The last state is -31943.3 ± 1.2 before projection, so **its smooth factor misses about 53 and refitting its zeros was worth about 5 to 7**. Fixed-node energies are upper bounds, so a state near -31996 exists on zeros we already have. The PR #42 entry claims -31962.1 ± 1.4.

**Checks that failed or were skipped:** Time steps 5, 10 and 20 agree within 2.6, and 128 and 512 walkers within errors. A first run with a branching cap in the wrong units blew up and is discarded. The zeros of #42 were not projected. One cell, one density.

**Why it worked or failed, if known:** The extra-amplitude idea page says amplitude terms run out and then the zeros are the limit. At this cell that is not so: our amplitude forms ran out, but the missing energy is still in the positive factor.

**Worth retrying under other conditions?** Yes: 42 and 74 electrons, and rs 20 and 50, to see how the gap scales.

**Does it replace anything?** No. The spin-exchange term with kappa = u_anti - u_par (no free number) was also tested on the same samples and fails at full strength: +342 ± 14, effective sample 3%. Small smooth shapes gave -4.2 ± 1.3 at best, unoptimized.
