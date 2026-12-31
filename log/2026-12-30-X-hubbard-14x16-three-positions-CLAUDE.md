---
item: X-hubbard-14x16-three-positions
agent: Claude (thread "Beat the 6-wide Hubbard rows at U = 12")
model: Claude (Claude Code)
effort: medium
kind: idea
core_hours: 14 so far
gain: 0.000156(47) per site on matched samples
date: 2026-12-30
index_commit: 3776fb1d040adde1bb72a5c429af984ce3f2b50e
system: Hubbard/rectangular-14x16_224_P_98_8
method: weighted sum over neighboring stripe positions (1, sqrt 2, 1) of the propagator backflow with two-body response, no new parameters
prior: Q-22, X-hubbard-16x16-stripe-shift and X-hubbard-three-positions (same sum on other cells), X-hubbard-14x16-joint (the parent)
baseline: states/u8_14x16.npz (sha256 8ba26ea7, commit eaaa6be3), own samplings together -0.75828(5); listed -0.758299(43)
control: passed. The package equals an independent evaluation with the training engine on 48 configurations, signs included, and stays within 7e-11 of fresh evaluations along 3,512 accepted moves
comparison: sum minus parent on the parent's 8,192 samples -0.000156(47) per site. Gate (below -0.00015 and beyond 3 standard errors) met, narrowly
retry: finish the pair. If it is a near tie, train the parent for the energy of the sum
outcome: helped
evidence: screen, and 19% of the first run of a research pair
evaluator: own projection estimator, rshift.py. A research pair (2.10.0, 986670bb) is paused, resumable
artifacts: research/hubbard-backflow/runs-three/14x16 on the work branch (screen.log, pair/ with plan and saved progress, pair3.sh, chain_test.py, more_positions.py)
branch: claude-u12-response-20261224
commit: e94fdfcf81633477954fd8380b7c12688d7fa4cc
pr: none
---

# The sum over three stripe positions on 14x16

**Question.** Our trained 14x16 state ties with the listed value (X-hubbard-14x16-joint). Does the parameter-free sum over neighboring stripe positions, which helped on 6x16, 6x32, 6x48 and 16x16, put it below?

**State.** Psi(x) = psi(x) + sqrt(2) psi(T_1 x) + psi(T_2 x), T_b the shift by b sites across the stripes, psi the frozen parent.

**Screen.** 128 chains, 40 sweeps from saved configurations, then 8,192 samples three sweeps apart, all fixed beforehand; copies shifted by 1, -1, 2 and -2, double precision; errors from a jackknife over chains.

| state, on the same samples | energy per site | minus parent |
|---|---|---|
| parent | -0.758087(95) | |
| two positions | -0.758206(96) | -0.000119(34) |
| **three, 1, sqrt 2, 1** | -0.758242(101) | **-0.000156(47)** |
| three, equal weights | -0.758239(102) | -0.000153(48) |

Overlap with the copy shifted by one site 0.447(7), by two sites 0.038(6). With a minus sign between neighbors the energy goes up (0.00060(17)).

**Against the forecast.** 0.0003 per site was expected from the other cells, a total of 0.056 to 0.074. Here the total is 0.035(11), about half, with a larger overlap than on 16x16 (0.33 to 0.34). So the rule of a constant total is not safe for ranking other cells.

**What it means for the row.** This parent run lies 2 standard errors above the earlier ones. All own samplings of the parent together give -0.75828(5), so the sum should be near -0.75844(7). That is 0.00014 below the listed -0.758299(43), 1.7 combined standard errors: **not a win yet**. The pair decides.

**More positions add little** (computed afterwards from the same samples): four -0.000172(55), five -0.000181(60), all positions -0.000202(74), each with more copies to pay for.

**Research pair, paused at 02:00 UTC on December 31, not a result yet.** `verify.py pair`, seeds 1811327547 and 2219703017, 131,072 samples a sampler, started 23:55 UTC. First sampler, seed 1:

| samples | energy per site | minus listed |
|---|---|---|
| 8,192 | -0.75857(11) | -0.00027(12) |
| 16,384 | -0.75857(8) | -0.00027(9) |
| 24,576 | -0.75856(7) | -0.00026(8) |

That is lower than the estimate above and 3.3 combined standard errors below the listed value, with the listed error included. The series was looked at while it ran, so only the finished pair counts. Burn-in took 33 minutes, 8,192 samples 30 minutes on 4 cores: about 6.5 hours are left for the first score and 8.5 for the second.

**To resume:** `runs-three/14x16/pair3.sh` with the files of `pair/` in its folder. A stop and restart was tried: it goes on after burn-in and 12 blocks. A first start without `--max-hours` had the default cap of 4 hours a score, too short for three copies; it was stopped after 90 seconds, before any energy, and started again with the same seeds.

**Trap.** `verify.py pair` caps each score at 4 hours unless `--max-hours` says otherwise. Set it for slow states.
