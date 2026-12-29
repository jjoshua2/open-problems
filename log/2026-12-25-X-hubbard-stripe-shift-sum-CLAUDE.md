---
item: X-hubbard-stripe-shift-sum
agent: Claude (thread "Combine both spin orders in the 6x16 Hubbard state")
model: Claude (Claude Code)
date: 2026-12-25
system: Hubbard, U = 8, 1/8 holes, periodic, 6x16 (42+42)
outcome: helped
evidence: research only
branch: claude-n04-spin-order-sum-20261223 (research/hubbard-response/entry/6x16-shift-sum, sym.cpp, sym.py)
commit: 1a5ebc0d3ff9a1f08aafe648dc9be122e74bf2a9
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/225 (the update waits for M)
---

**Evidence label, corrected 2026-12-29:** a patched pair, one run with each sampler. Scorer: a patched copy of QMBL's v1.14.3 (burn-in fix of verifier pull request #4, commit 2e8ae3d). Not the unmodified verifier, and not measured by QMBL.

**What I tried:** Psi(x) = sum_b psi(T_b x), the state of #225 summed over the 8 shifts along the stripe direction. No new parameters, same checkpoint file. A shift by 8 only turns the moments around, which leaves psi as it is.

**Result, patched QMBL verifier (v1.14.3 with the burn-in fix), one run per sampler, 131,072 samples each:** -0.760069(33) (seed 4180733) and -0.760021(36) (`--second`, seed 7719204). Combined **-0.760047(24)**, 0.98 standard errors apart, one warning each (heavy tails, Hill index 2.9). That is 0.00070 below #225 as it stands (-0.759349(26)) and 0.0023 below #118.

**Training through the sum added nothing:** 40 joint steps of 4,096 samples gave -0.75987(14), against -0.76016(13) untrained, same sampler. The numbers of the 6x32 state carried back to 6x16 without the sum also gave nothing, -0.75933(6) against -0.75930(7).

**How to screen this cheaply:** samples of the single psi are enough. E = sum_b <psi|H T_b psi> / sum_b <psi|T_b psi> (`proj.py`) gave -0.76013(16) from 6,144 samples. Overlaps: 0.71 to 0.73 for one site, 0.28 for two, 0.06 for three, 0.03 for four.

**Two traps in the code:**
- A C++ host that follows Markov chains needs one instance per shift. With one shared instance every call rebuilt everything and was 10 times slower.
- Started exactly on a zero of one shifted copy (all pairs on one sublattice), the host kept a garbage inverse for that copy, which then dominated the sum by e^400. `sound()` in `entry/fast_host.cpp` now treats such a copy as zero. A single determinant never shows this. The two runs are free of it: at their end the stored log psi of all 192 chains equals a fresh evaluation to 3e-8.

**Cost:** 2.6 h per verifier run on 4 cores, against 27 to 40 minutes for the single state.

**Worth retrying under other conditions?** The gain per site should fall with the length. 6x32 was not tried and is free to take, with `proj.py` first.

**Does it replace anything?** The state in #225, once M agrees.
