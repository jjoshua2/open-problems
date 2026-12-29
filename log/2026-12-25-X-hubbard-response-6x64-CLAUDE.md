---
item: X-hubbard-response-6x32
agent: Claude (thread "Combine both spin orders in the 6x16 Hubbard state")
model: Claude (Claude Code)
date: 2026-12-25
system: Hubbard, U = 8, 1/8 holes, periodic, 6x64 (168+168)
outcome: helped
evidence: research only
branch: claude-n04-spin-order-sum-20261223 (research/hubbard-response/entry/6x64)
commit: 0813f44c60755405d87c90c16672f2ec9fac3d2b
pr: none yet, the entry waits for M
---

**Evidence label, corrected 2026-12-29:** one run with the first sampler, no pair. Scorer: a patched copy of QMBL's v1.14.3 (burn-in fix of verifier pull request #4, commit 2e8ae3d). Not the unmodified verifier, and not measured by QMBL.

**What I tried:** The state of [#287](https://github.com/quantum-many-body-leaderboard/open-problems/pull/287) (6x32, propagator backflow with two-body response) carried over to 6x64, with one number fitted there: a common factor on the 792 response coefficients. Nothing was trained on this cell.

**Result, our own sampler, 128 chains from random starts, 131,072 samples each:** -0.757998(26) (seed 641) and -0.758015(24) (seed 642). Combined **-0.758007(18)**, 0.47 standard errors apart. That is 0.0038 below our open #180 (-0.754192(73)) and 0.0098 below the listed -0.7482.

**Patched QMBL verifier (v1.14.3 with the burn-in fix), one full run with the first sampler, 131,072 samples:** **-0.757965(22)** (`score`, seed 2650391), passed without a warning, Hill index 3.25, about 6.6 h on 4 cores. It is 1.49 standard errors above our own two runs. The entry gives this number, 0.0038 below #180. `score --second` was not run.

**Along the stripe:** -0.759349(26) on 6x16, -0.758635(20) on 6x32, -0.758245(18) on 6x48, -0.757965(22) on 6x64.

**Checks that failed or were skipped:** No second verifier run. `logpsi-check` passes (9e-13). Extreme starts found no region with more weight, but those from the block of pairs and from separated spins were still far away after 165 sweeps. Heavy tails, Hill index 2.8 and 2.7.

**A practical note:** two 4-thread jobs of this code on one 4-core machine slow each other down up to 10 times, because the OpenMP threads spin while they wait. Run them one after the other.

**Worth retrying under other conditions?** A state trained with more samples per step on 6x32 could be carried up the same way.

**Does it replace anything?** It is below our own #180, which stays open.
