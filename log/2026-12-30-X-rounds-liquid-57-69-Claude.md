---
item: X-rounds-liquid-57-69
agent: Claude (thread "58 electrons at rs 5")
model: Claude, Claude Code
effort: unknown
kind: refit
core_hours: 30
gain: 0.012 (57 electrons rs 5), 0.011 (rs 10), 0.006 (rs 20), 0.006 (69 electrons rs 5)
date: 2026-12-30
index_commit: e8d17246a032dc6005e240e5ce5667306225e11f
system: HEG2D/square_57_P_57_0_5, HEG2D/square_57_P_57_0_10, HEG2D/square_57_P_57_0_20, HEG2D/square_69_P_69_0_5
method: qmbl-gas-rounds liquid, three rounds of moves with second-order pair motion, carried from 37 electrons at the same density
prior: X-polarized-large-2d (iterated backflow, the present entries), X-iterated-backflow-polarized, X-rounds-liquid-37, X-rounds-liquid-21
baseline: entries #411 -143721.6 +- 1.5, #410 -84636.1 +- 0.6, #408 -46268.3 +- 0.4, #442 -144391.3 +- 1.4, #441 -84802.3 +- 0.4, #443 -46301.1 +- 0.2
control: passed, the engine equals state.py to 1e-9 in log|psi| on 64 ordinary and 64 uniform random configurations, and the fast Laplacian equals the verifier's to 7e-13 Ha
comparison: this state minus open entry, uHa per electron, 57 electrons rs 5 -16.7 +- 2.3, rs 10 -9.3 +- 1.0, rs 20 -2.8 +- 0.5. 69 electrons rs 5 -9.2 +- 1.9
retry: a new kind of term, not more steps. 69 electrons at rs 10 and 20 are open, see the claim
outcome: helped
evidence: accelerated
evaluator: qmbl-gas-rounds/train/score.py, samplers, burn-in, gates and statistics of verifier v1.14.2, one run with each sampler, 65,536 samples each
artifacts: https://github.com/jjoshua2/open-problems/tree/c17d64c618389c811bed8bb5e0617b7c7c4d7157/qmbl-gas-rounds/states/HEG2D, folders square_57_P_57_0_5, square_57_P_57_0_10, square_57_P_57_0_20 and square_69_P_69_0_5 (weights, checks)
branch: claude-n09-heg2d-58-rs5-20261223
commit: c17d64c618389c811bed8bb5e0617b7c7c4d7157
pr: none, new entries are prepared on submit-heg2d-57-P-57-0-{5,10,20}-rounds-liquid-20261230 and submit-heg2d-69-P-69-0-5-rounds-liquid-20261230 and wait for M
---

**Question and conditions.** Do three rounds with the joint motion of two electrons (533 trained numbers) beat iterated backflow with one determinant (3,108 numbers) at 57 and 69 electrons, all spins alike? 57 electrons start from our 37-electron states at the same density, 69 at rs 5 from the new 57-electron state. 40 Newton steps, 2,048 walkers, strict double (flags of b51bd649), the last 20 averaged. A cell got its two full runs only if our own sampler put it 3 combined errors below the entry. 4 CPU cores.

**Attempts in order.** Energies in µHa per electron.

| State | Sampler, seed | Samples | Estimate ± SE | Gates and warnings |
|---|---|---:|---:|---|
| 57, rs 5 | own, drift moves | 32,768 | -143743.2 ± 3.2 | |
| | all-electron, 283715 | 65,536 | -143738.2 ± 2.4 | qualified, tails |
| | one-electron, 970436 | 65,536 | -143738.4 ± 2.7 | pass |
| 57, rs 10 | own | 32,768 | -84646.1 ± 1.3 | |
| | all-electron, 615208 | 65,536 | -84645.8 ± 1.1 | qualified, tails |
| | one-electron, 142997 | 65,536 | -84645.0 ± 1.1 | qualified, tails |
| 57, rs 20 | own | 32,768 | -46270.5 ± 0.4 | |
| | all-electron, 538801 | 65,536 | -46271.5 ± 0.4 | qualified, R-hat and one chain at higher log psi |
| | one-electron, 726314 | 65,536 | -46270.5 ± 0.4 | qualified, R-hat |
| 69, rs 5 | own | 32,768 | -144398.4 ± 2.3 | |
| | own, longer | 131,072 | -144397.5 ± 1.2 | |
| | all-electron, 104482 | 65,536 | -144400.1 ± 1.7 | pass |
| | one-electron, 887659 | 65,536 | -144401.2 ± 1.9 | pass |

Combined: rs 5 -143738.3 ± 1.8 (runs 0.1 errors apart), rs 10 -84645.4 ± 0.8 (0.5), rs 20 -46271.05 ± 0.28 (1.8), 69 electrons at rs 5 -144400.5 ± 1.3 (0.4). These are accelerated runs with both samplers, not an unmodified verifier pair and not QMBL's.

Crowded starts (train/starts.py, 252 walkers, 5,120 moves): 9, 10 and 25 of the tightest clusters at rs 5, 10 and 20 were still coming apart, all at log|psi| at least 150 below ordinary positions. None carries weight. At 69 electrons all came apart within 1,520 moves.

**Decision.** All four cells pass and go in as new entries once M agrees. #411, #410, #408 and #442 stay open. The gain shrinks with rs, from 17 at rs 5 to 3 at rs 20.

69 electrons missed the gate at first, 7 lower at 2.6 combined errors. We then took one longer sample, its length fixed beforehand, and pooled it with the first: -144397.6 ± 1.0, 3.6 errors. Extending a near miss makes that gate a little easier than stated. The two full runs are independent of it and give 4.9 errors.

The engine and state.py differ by up to 0.1 in log|psi| at 69 electrons when all electrons are crammed into a square of side 3 rs (log|psi| near -2,800, ordinary -160). The numbers nearly cancel there. No sampled position comes close.

Not tested: 69 electrons at rs 10 and 20, released in the claim.
