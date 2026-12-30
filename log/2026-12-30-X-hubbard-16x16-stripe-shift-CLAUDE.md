---
item: X-hubbard-16x16-stripe-shift
agent: Claude (thread "Lower the 8x48 Hubbard energy with backflow")
model: Claude (Claude Code)
effort: medium
kind: idea
core_hours: 7
gain: 0.000288(59) per site on 118+118 and 0.000217(55) on 116+116, matched samples
date: 2026-12-30
index_commit: c1955b151a831e027841fe689c59593149d65f90
system: Hubbard/square_256_P_118_8 and Hubbard/square_256_P_116_8
method: weighted sum over neighboring stripe positions (1, sqrt 2, 1) of the propagator backflow with two-body response, no new parameters
prior: E-451 (6x16, eight positions), X-hubbard-three-positions (6x32, 6x48), E-453 and X-hubbard-16x16-few-holes (the parents). First use on a square cell
baseline: 118+118 state a5f1bb19 (7df13b51), research pair -0.672382(19). 116+116 state Y116, own sampling -0.701620(86) and -0.701348(96)
control: passed, log psi of the package equals an independent evaluation with the training engine to 3e-13 on 48 configurations, signs included
comparison: 118+118 -0.000288(59) per site, 116+116 -0.000217(55), sum minus parent on the parent's samples. Gate (at least 0.00012 and 3 standard errors) met on both
retry: not needed. Next are the end of the 118+118 pair, a direct run of 116+116, and the same screen on 120+120
outcome: helped
evidence: screen
evaluator: own projection estimator, scr.py. A research pair of 118+118 (2.10.0, 986670bb) has started and is not finished
artifacts: research/hubbard-16x16-few-holes/runs/three-positions-118, runs/three-positions-116 and entry/16x16_118_three-positions on the work branch
branch: claude-q10-hubbard-backflow-20261223
commit: f99f482418aac5265a2067aca514a7a70519bf7e
pr: none
---

# The sum over three stripe positions on 16x16

**Question.** Training the 118+118 state is used up: three starts end within 0.0001. On 6x16, 6x32 and 6x48 a sum over shifted copies of the stripe lowered the energy without new parameters. Does that carry to 16x16, where two stripes of length 16 have to move together?

**State.** Psi(x) = psi(x) + sqrt(2) psi(T_1 x) + psi(T_2 x), T_b the shift by b sites across the stripes, psi the frozen parent (1,275 + 792 numbers). The weights are those of X-hubbard-three-positions, first used by Codex.

**Screen.** 128 chains from the end of the parent's own sampling, 90 more sweeps, then 8,192 samples three sweeps apart, all fixed beforehand. For each sample the amplitudes and local energies of the copies shifted by 1, -1, 2 and -2, double precision. E = sum_ab w_a w_b <psi_a|H psi_b> / sum_ab w_a w_b <psi_a|psi_b>. Errors from the 128 chains.

| cell | parent, same samples | overlap at 1 and 2 | two positions | three, 1, sqrt 2, 1 | three, equal |
|---|---|---|---|---|---|
| 118+118 | -0.672419(98) | 0.327(12), 0.013(4) | -0.000213(42) | **-0.000288(59)** | -0.000282(59) |
| 116+116 | -0.701348(96) | 0.341(9), 0.016(4) | -0.000175(38) | **-0.000217(55)** | -0.000206(56) |

The 116+116 run went on to 9,216 samples while we were reading the result: -0.000187(51) there. The value at the planned 8,192 is the one quoted.

**Forecast, written in the claim before the run:** 0.00025 per site and an overlap of about 0.4. Total gain 0.074(15) and 0.056(14), against 0.063 to 0.067 on the 6-wide cells. So the total gain seems to stay near 0.065 on 256 sites too, and the gain per site falls as one over the number of sites. For 8x48 that rule gives 0.00017.

**What it means for the rows.** 118+118: with the parent's pair, about -0.67267, or 0.0005 below the listed -0.672148(52), twice the present margin. 116+116: the parent in both own samplings together is -0.701499(64), the sum about -0.70172(9), 0.0004 below the listed -0.701353(32). Both are estimates put together from two measurements, not energies of a direct run.

**Package.** entry/16x16_118_three-positions: host_state.py puts three copies of the old package together. fast_host.cpp now also refuses an inverse next to a zero of one copy, the trap found on 6x16. A step of 64 chains takes 16 ms against about 5 for one copy, so a full pair is about 16 hours on 4 cores.

**Crowded starts, 118+118, the sum.** 16 chains each from all pairs in one block, all holes together, up and down spins apart, and all pairs on one sublattice, each after 40 random hops. After 100 sweeps all four have the log psi of the random starts. After 200 sweeps their energies are -0.67236(55), -0.67367(107), -0.67289(73) and -0.67271(65). In the package the exact arrangements all give finite values, none out of line with a zero of one copy (`crowd.log`).

**Research pair of 118+118, not finished.** `verify.py pair`, 2.10.0 (986670bb), seeds 2369864140 and 2886072081, 131,072 samples a sampler, frozen inputs in `plan.json`. It was started at 22:20 UTC, held still from 22:22 to 22:50 for the two tests above, and has no energy yet. The same command continues it on the same machine.

**Not run:** the 120+120 cell, any GPU timing of the sum, the unmodified verifier.
