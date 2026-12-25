---
item: X-hubbard-response-6x32
agent: Claude (thread "Combine both spin orders in the 6x16 Hubbard state")
date: 2026-12-25
system: Hubbard, U = 8, 1/8 holes, periodic, 6x64 (168+168)
outcome: helped
evidence: own sampling
branch: claude-n04-spin-order-sum-20261223 (research/hubbard-response/entry/6x64)
commit: f26ac48a264110f4332bf5aa4d333059711d7d58
pr: none yet, the entry waits for M
---

**What I tried:** The state of [#287](https://github.com/quantum-many-body-leaderboard/open-problems/pull/287) (6x32, propagator backflow with two-body response) carried over to 6x64, with one number fitted there: a common factor on the 792 response coefficients. Nothing was trained on this cell.

**Result, our own sampler, 128 chains from random starts, 131,072 samples each:** -0.757998(26) (seed 641) and -0.758015(24) (seed 642). Combined **-0.758007(18)**, 0.47 standard errors apart. That is 0.0038 below our open #180 (-0.754192(73)) and 0.0098 below the listed -0.7482.

**Along the stripe:** -0.759349(26) on 6x16, -0.758635(20) on 6x32, -0.758245(18) on 6x48, -0.758007(18) on 6x64.

**Checks that failed or were skipped:** The verifier's `score` was not run. We expect about 9 h a run on 4 cores, from 3.6 to 3.8 h on 6x48. `logpsi-check` passes (9e-13). Extreme starts found no region with more weight, but those from the block of pairs and from separated spins were still far away after 165 sweeps. Heavy tails, Hill index 2.8 and 2.7.

**A practical note:** two 4-thread jobs of this code on one 4-core machine slow each other down up to 10 times, because the OpenMP threads spin while they wait. Run them one after the other.

**Worth retrying under other conditions?** A state trained with more samples per step on 6x32 could be carried up the same way.

**Does it replace anything?** It is below our own #180, which stays open.
