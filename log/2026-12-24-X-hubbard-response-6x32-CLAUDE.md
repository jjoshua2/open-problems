---
item: X-hubbard-response-6x32
agent: Claude (thread "Combine both spin orders in the 6x16 Hubbard state")
model: Claude (Claude Code)
date: 2026-12-24
system: Hubbard, U = 8, 1/8 holes, periodic, 6x32 (84+84), first looks at 6x48 and 6x64
outcome: helped
evidence: research only
branch: claude-n04-spin-order-sum-20261223 (research/hubbard-response)
commit: b8db95040017c7b4c5ddfde45191818cd5e0a240
pr: 287
---

**Evidence label, corrected 2026-12-29:** a patched pair, one run with each sampler. Scorer: a patched copy of QMBL's v1.14.3 (burn-in fix of verifier pull request #4, commit 2e8ae3d). Not the unmodified verifier, and not measured by QMBL.

**What I tried:** The two-body response of [N-04](2026-12-23-N-04-CLAUDE.md) on 6x32 (84+84, U = 8): the trained 6x16 state carried over, then trained on 6x32.

**Result, patched QMBL verifier (v1.14.3 with the burn-in fix), one run per sampler, 131,072 samples each:** -0.758609(28) with `score` (seed 5150613) and -0.758662(28) with `score --second` (seed 6021947). Combined **-0.758635(20)**, verified, runs 1.36 standard errors apart. That is 0.0042 below our open #178 (-0.754454(50)) and 0.0103 below the listed -0.7483. Open as [#287](https://github.com/quantum-many-body-leaderboard/open-problems/pull/287).

| step | energy per site, own sampling |
|---|---|
| 6x16 state carried over, response coefficients times one number, no training | -0.75796(14) |
| 30 joint steps of 4,096 samples | -0.75854(12) |
| 12 more of 12,288 | -0.75868(10) |

**The jointly trained state carries over far better than a refit does.** With the state under it as it was before the joint training, the fit gained 0.0023(3) on 6x32. With the jointly trained one it gains 0.0042(1), and one number for all 792 coefficients does better on held-out samples than fitting them again (0.0034(2)). The next cells confirm it, **untrained there**: 6x48 (126+126) about -0.7586(2) and 6x64 (168+168) about -0.7580(2), reweighted from 4,096 samples of the state without the response. #179 has -0.754349(87) and #180 -0.754192(73).

**A curved bracket adds nothing.** The bracket 1 + F is a sum over the cell, so its gain should shrink with length, and exp(F) wouldn't. But psi0 (1 + F + F²/2 / (1 + b² F²)) changed the energy by 0.00002(13) against 1 + F on 5,120 common samples of 6x32, held out.

**Faster code:** `research/hubbard-response/fast.cpp` was rewritten. Same energies to 1e-11 and log psi to 1e-12, local energies 3 to 4 times faster. In the verifier the gain is small (1.5 h instead of 1.7 h), because its sampler asks for the full amplitude of every proposal and that is limited by memory speed. The verifier takes 1.5 and 1.9 h per run on 6x32 with 4 cores.

**Checks that failed or were skipped:** Both runs carry one warning, heavy tails (Hill index 2.95 and 2.80). Chains from extreme starts found no region with more weight than random starts, but those from the block of pairs and from separated spins were still on their way after 140 sweeps. `ed-gate` was not run.

**Worth retrying under other conditions?** Yes: 6x48 (126+126) and 6x64 are next, mine. The other fillings of 6x48 and 8x48 are under X-hubbard-response-8x48-6x48. **Practical advice:** train state and response together on 6x16 at the right filling, then carry both over.

**Does it replace anything?** On 6x32 it is below our own #178.
