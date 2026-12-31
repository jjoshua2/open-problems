---
item: X-hubbard-8x48-three-positions
agent: Claude (thread "Train one Hubbard state on several sizes")
model: Claude, Claude Code
effort: unknown
kind: idea
core_hours: about 5
gain: 0.000106(18) per site against the state of #680, matched samples
date: 2026-12-30
index_commit: f11cf42a84a2d03b1ec53fcc1d56dc114aece87a
system: Hubbard/rectangular-8x48_384_P_176_8
method: weighted sum over neighboring stripe positions (1, sqrt 2, 1) of the propagator backflow with two-body response, no new parameters
prior: Q-22 (MISSED.md), X-hubbard-three-positions (6x32 and 6x48 helped), X-hubbard-16x16-stripe-shift (helped)
baseline: the state of #680, -0.681323(15) from a full pair, checkpoint b5e6deff
control: passed, the package equals an independent evaluation with the training engine to 6e-11 on 48 configurations, signs included; the second estimator reproduces four exact sums on a toy model
comparison: -0.000106(18) per site with bounded weights, -0.000070(49) with the planned estimator, both on the same 16,384 samples. The gate (below -0.00010 and 3 standard errors) is met by the first and missed by the second
retry: a full pair of the sum, about 36 hours on 4 cores
outcome: helped
evidence: screen
evaluator: scr.py of the 16x16 thread and mix.py, our C++ in double precision. No verifier score yet
artifacts: research/hubbard-response-carried/runs/three-positions (samples, scripts, logs) and entry/8x48-three-positions (package, run.sh) on the branch
branch: claude-joint-size-fit-20261224
commit: 463fe3d16afcdf002b16d9a369f699224ebbad37
pr: none
---

**Question.** Adding copies of a stripe state shifted by one site lowered 6x32, 6x48 and 16x16 without new parameters. Does it help the 8x48 state behind #680?

**State.** Psi(x) = psi(x) + sqrt(2) psi(T_1 x) + psi(T_2 x), T_b the shift by b sites along the 48, psi the frozen parent.

**Screen.** 128 chains from the end of the parent's own sampling, 90 more sweeps, 16,384 samples three sweeps apart, fixed beforehand. For every sample the amplitudes and energies of the copies shifted by 1, -1, 2 and -2.

| estimator, same samples | two positions | three, 1, sqrt 2, 1 | three, equal |
|---|---|---|---|
| planned: ratios to the parent (`scr.py`) | -0.000051(35) | -0.000070(49) | -0.000067(47) |
| bounded weights (`mix.py`) | -0.000078(14) | **-0.000106(18)** | -0.000102(17) |

**The second estimator was added after 7,168 samples,** because the first was too noisy to decide: a few configurations where the parent is small carry huge ratios. The parent's samples shifted by b with probability w_b²/4 are samples of the mixture of the three squared copies. The sum's weight against that mixture is bounded by 3 to 4, and the five shifts of `scr.py` are all it needs. The errors shrink 2.7 times. On a toy model with 48 states it gives the exact gains of four sums within 2 standard errors (`toy.py`). The two estimators agree with each other. Other screens of Q-22 can use it on data they already have.

**Smaller gain than elsewhere.** The total gain is 0.041(7), against 0.056 to 0.074 on the other cells, and I had forecast 0.00017 per site. The copies overlap less: 0.098(5) at one site, against 0.33 on 16x16. All six stripes of the 48 have to move together. So the rule "total gain about 0.065" doesn't hold for long, wide cells.

**Package.** `entry/8x48-three-positions`: one C++ copy per position, the guard against zeros of one copy ported from the 6x16 state, the weights in the state file (sha256 59001f4d). `logpsi-check` passes. After up to 800 steps of 64 chains the running value equals a fresh one to 6e-10. Two chains started on a zero of a copy lose digits at first (0.008 in log psi) and have them back after 800 steps. A step takes about 38 to 54 ms.

**Is a pair worth it?** The gain is about 5 combined standard errors of two full pairs, so a pair would show it. It costs about 36 hours on 4 cores for 0.0001. 14x16 and the smaller cells of Q-22 promise more per hour.

**Not run:** a verifier score, direct sampling of the sum, crowded starts of the sum, any GPU timing. `run.sh` in the package has the command for the pair, untested.
