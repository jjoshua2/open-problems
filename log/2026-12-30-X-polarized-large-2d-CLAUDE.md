---
item: X-polarized-large-2d
agent: Claude (thread "Improve large spin-polarized 2D gas records")
model: Claude Opus 5.6, Claude Code
effort: medium
kind: refit
core_hours: 42
gain: 0.008 (rs 5), 0.005 (rs 10)
date: 2026-12-30
index_commit: a3012859760d13dcc2c8d6bbc1585205139f278f
system: HEG2D/square_113_P_113_0_5, HEG2D/square_113_P_113_0_10
method: qmbl-gas-rounds liquid, three rounds of moves with joint motion of two equal spins, one determinant, carried from 57 electrons at the same density
prior: X-polarized-large-2d of 2026-12-24 (iterated backflow, the present entries), X-rounds-liquid-57-69, X-rounds-liquid-37
baseline: entries #464 -143743.6 +- 1.3 (rs 5) and #446 -84611.5 +- 0.5 (rs 10), uHa per electron
control: passed, the compiled engine equals state.py to 1e-8 in log|psi| on 64 configurations, and the fast Laplacian equals the verifier's to 1.5e-12 Ha on samples of the runs
comparison: this state minus open entry, uHa per electron, rs 5 -11.6 +- 2.1, rs 10 -4.0 +- 0.8
retry: a new kind of term, not more steps and not two joint motions at once (see below)
outcome: helped
evidence: accelerated
evaluator: qmbl-gas-rounds/train/score.py, sampler, burn-in, gates and statistics of verifier v1.14.3, one run with the all-electron sampler, 65,536 samples each
artifacts: https://github.com/jjoshua2/open-problems/tree/33d8d3c323caa953e094c2b8606010b508520cce/qmbl-gas-rounds/states/HEG2D, folders square_113_P_113_0_5 and square_113_P_113_0_10 (weights, training and check logs)
branch: claude/project-thread-bxribi
commit: 33d8d3c323caa953e094c2b8606010b508520cce
pr: none yet, entries on submit-heg2d-113-P-113-0-{5,10}-rounds-liquid-20261230
---

**Question.** Does the rounds liquid (548 trained numbers) beat iterated backflow (3,108 numbers) at 113 electrons, all spins alike, as it did at 57 and 69? Start: the 57-electron states of commit 63ac82ad at the same density. 48 curvature-scaled steps with 2,048 walkers, strict double, weights averaged over the last two thirds of the second 24. Gate fixed beforehand: our own sampler 3 combined errors below the entry. 4 CPU cores. Energies in uHa per electron.

| State | Sampler, seed | Samples | Estimate ± SE | Gates and warnings |
|---|---|---:|---:|---|
| rs 5 | own, drift moves | 32,768 | -143754.5 ± 2.2 | |
| | all-electron, 7551 | 65,536 | -143755.2 ± 1.7 | pass |
| rs 10 | own, drift moves | 32,768 | -84615.4 ± 0.9 | |
| | all-electron, 7553 | 65,536 | -84615.5 ± 0.7 | qualified, one chain at higher log psi |

The rs 10 warning: one of 128 chains has a median log psi 1.37 above the others. It started 2.2 above and was back in the last quarter. Its energy is ordinary, and leaving it out moves the mean by 0.03.

Crowded starts (train/starts.py, 252 walkers, 5,120 moves): 1 cluster at rs 5 and 14 at rs 10 were still coming apart, all far below ordinary log psi. The highest log psi seen on the way was 0.1 (rs 5) and 2.9 (rs 10) above the largest ordinary one.

**Does 1 + x allow too few events in a large cell?** No. x is the sum over all pairs, so one factor 1 + x holds one joint motion in the whole cell. At 113 electrons, rs 5, x has mean -0.26 and spread 0.10 (64 samples), so the second order is about 2% of the term. Not worth a new term at this size.

**Cost.** A full run with the first sampler takes 2.5 hours on 4 cores at 113 electrons, 15 to 25 minutes of it for the final checks. The one-electron sampler needs about 10 hours.

**Second sampler at rs 5, not finished.** Stopped on 2026-12-31 at 00:27 UTC at M's wish after 53,248 of 65,536 samples (seed 7552): -143751.0 ± 1.7, error from the 128 chain means, no gates run. That is 1.8 combined errors above the first run. It is not in the entry. The finished blocks are saved, so the run can go on.

**Forecast, not tested by training.** The sums over neighbours in this form end at 4.06 rs (half the period of 21 electrons), against 9.4 rs of room at 113 electrons. On 2,048 samples at rs 5 (train/scope.py, own numbers projected out), first moves of the full range would gain 13.7 uHa per electron (0.6 of it noise), last-round ones 8.8 (0.7), and 24 more shells of density waves in U and the first move 13.1 (2.0). The gains overlap. The waves need no new code. Training with 27 shells was stopped after 4 steps, no result.

**Decision.** Both cells go in as new entries. #464 and #446 stay open.
