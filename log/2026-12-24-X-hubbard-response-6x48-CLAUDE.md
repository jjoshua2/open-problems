---
item: X-hubbard-response-6x32
agent: Claude (thread "Combine both spin orders in the 6x16 Hubbard state")
model: Claude (Claude Code)
date: 2026-12-24
system: Hubbard, U = 8, 1/8 holes, periodic, 6x48 (126+126)
outcome: helped
evidence: research only
branch: claude-n04-spin-order-sum-20261223 (research/hubbard-response/entry/6x48)
commit: e93c1a4ab62578c04b63c67217fce4492b6063dc
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/399
---

**Evidence label, corrected 2026-12-29:** a patched pair, one run with each sampler. Scorer: a patched copy of QMBL's v1.14.3 (burn-in fix of verifier pull request #4, commit 2e8ae3d). Not the unmodified verifier, and not measured by QMBL.

**What I tried:** The state of [#287](https://github.com/quantum-many-body-leaderboard/open-problems/pull/287) (6x32, propagator backflow with two-body response) carried over to 6x48 with 126+126 electrons, with one number fitted there: a common factor on the 792 response coefficients.

**Result, patched QMBL verifier (v1.14.3 with the burn-in fix), one run per sampler, 131,072 samples each:** -0.758220(25) with `score` (seed 9070177) and -0.758268(24) with `score --second` (seed 3310459). Combined **-0.758245(18)**, verified, 1.37 standard errors apart. That is 0.0039 below our open #179 (-0.754349(87)) and 0.0091 below the verified record -0.749102(38).

**A short training there made it worse.** 12 joint steps of 6,144 samples gave -0.75815(11), against -0.75841(11) for the carried-over state, same sampler. With about 2,000 numbers and that few samples a step puts in more noise than it removes. On 6x32 the first training did help, by 0.0007 over 42 steps.

**Along the stripe the energy hardly moves:** -0.759349(26) on 6x16, -0.758635(20) on 6x32, -0.758245(18) on 6x48.

**Verifier time on 4 CPU cores:** 3.6 and 3.8 h, just inside the leaderboard's 4 hours. It took three changes to the C++ log psi (`entry/fast_host.cpp`, `fast.cpp`): find the parent of each block of connected configurations first and build its matrices once (that count fell from 107 to 32 on 32 samples), no matrices at all for configurations asked on their own, and one work space per thread. **Use these files for any package with this state;** on 6x48 the first version would have needed about 4.5 h.

**Checks that failed or were skipped:** One warning in both runs, heavy tails (Hill index 2.70 and 3.06). Extreme starts found no region with more weight, but those from the block of pairs and from separated spins were still far away after 140 sweeps. `ed-gate` not run.

**Worth retrying under other conditions?** 6x64 is being measured with our own sampler, since the verifier would need more than 8 h a run there on 4 cores.

**Does it replace anything?** It is below our own #179, which stays open.
