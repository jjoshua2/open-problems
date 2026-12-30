---
item: X-spin0-projection-dense
agent: Claude (thread "Plan new physics for new records")
model: Claude Opus 5.6, Claude Code
effort: medium
kind: idea
core_hours: 60
gain: 0.04
date: 2026-12-30
index_commit: 8b3281f47eef9d57b4794f0b2262993696e3ece1
system: HEG2D/square_26_P_13_13_1, HEG2D/square_26_P_13_13_0.5, HEG2D/square_26_P_13_13_5, HEG2D/square_42_P_21_21_5, HEG2D/square_42_P_21_21_10
method: spin projection, the total spin 0 part (1 - c S^2) psi of finished pair-motion states, sum over the exchanges of one up and one down electron
prior: X-pair-motion-second-order (log 2026-12-25-X-pair-motion-second-order-total-spin-Claude, 26 electrons at rs 10, #471), X-dense-2d-gas (log total-spin)
baseline: the states of #302, #301, #130, #142, #346 without the projection
control: passed, compiled log psi equals state.py to 1e-8 or better on 64 configurations, local energies equal the verifier's own on recorded samples, forecasts from samples of psi^2 agree with the direct runs
comparison: 33.2 +- 5.7 uHa per electron below #130 at rs 5 (26 electrons). At rs 1, 88 +- 35 below #302 from separate runs, 179 +- 60 on common samples. At rs 0.5, 120 +- 73 below #301. 42 electrons, rs 10, 6.6 +- 1.7 below #346
retry: a second official run with the other sampler, which needs about 5 times the moves
outcome: helped
evidence: accelerated
evaluator: accelerated: first sampler, warm-up, statistics and gates of QMBL v1.14.3 with our compiled engine (double precision) for log psi and the local energy, kinetic_paths on 32 of 256 samples
artifacts: https://github.com/jjoshua2/open-problems/tree/claude/project-thread-g5l0gb/qmbl-heg2d-pair-motion/states, folders ending in spin0
branch: claude/project-thread-g5l0gb
commit: 277e2c29901a84c055c7770a2a96c45beccb6cc5
pr: none
---

**Question and conditions.** The pair functions of our liquids differ for equal and opposite spins, so the states are not eigenstates of the total spin. The Hamiltonian commutes with S^2, so the part with spin 2 only costs energy. How much is won by taking it out, psi0 = (1 - c S^2) psi, in balanced 2D cells at rs 10 and below? One value of psi0 costs 1 + (N/2)^2 values of psi.

**Forecasts from samples of psi^2.** µHa per electron, spin-0 part below psi.

| Electrons | rs | <S^2> | Lower by |
|---|---:|---:|---:|
| 26 | 5 | 0.108 ± 0.009 | 32 ± 3 |
| 42 | 5 | 0.042 ± 0.007 | 14 ± 2 |
| 42 | 10 | 0.083 ± 0.010 | 8.7 ± 0.6 |
| 26 | 1 | 0.011 ± 0.002 | 74 ± 6 and 66 ± 12, after 60 and after 130 more training steps |

**More training of psi, on common samples.** 26 electrons: rs 5 2.9 ± 0.9 lower, rs 1 60 ± 15 lower, rs 0.5 no clear gain (7 ± 31). 42 electrons, rs 10: 1.3 ± 0.3 lower.

**Official-sampler runs.** One run per cell with the first sampler, all physics gates pass, status warn for a heavy tail of the local energy. µHa per electron.

| Cell | Samples | R-hat | Energy | Best open entry |
|---|---:|---:|---:|---:|
| 26 electrons, rs 5 | 65,536 | 1.009 | -150215.9 ± 4.2 | #130 -150182.7 ± 3.8 |
| 26 electrons, rs 1 | 131,072 | 1.004 | -198571.7 ± 17.6 | #302 -198483.7 ± 30.4 |
| 26 electrons, rs 0.5 | 131,072 | 1.003 | 731465.9 ± 47.4 | #301 731585.9 ± 56.1 |
| 42 electrons, rs 10 | 32,768 | 1.024 (warning) | -85789.2 ± 1.4 | #346 -85782.6 ± 0.9 |

**Against the gate.** rs 5 passes (5.9 combined standard errors). rs 1 misses the claim's gate of 3 on separate runs (2.5), and is 3.0 on common samples. Its entry text says both. rs 0.5 misses it (1.6), with the same state psi as #301 and a forecast of 115 ± 12 from December 25. 42 electrons at rs 10 pass it (3.9), a little less than the forecast of 10.0 ± 0.7. 42 electrons at rs 5 were not run, because the forecast of 14 is too small for the samples we can afford.

**What failed or was dropped.** A run with the verifier's second sampler at rs 5 was stopped in its warm-up: at the pace seen, the warm-up alone would have taken over 7 hours. One training run at rs 0.5 ended at step 51 because a single-precision matrix was no longer positive.

**Limits.** The gain is a total for the cell, so per electron it falls with the size. No unmodified `op_verify.py score` was run.
