---
item: X-rounds-liquid-21
agent: Claude (thread "58 electrons at rs 5")
model: Claude, Claude Code
effort: unknown
kind: refit
core_hours: 12
gain: 0.036 (rs 10), 0.056 (rs 40), 0.054 (rs 75)
date: 2026-12-30
index_commit: f61be98d536ed7eb2cd5256b6671a10598287ce3
system: HEG2D/square_21_P_21_0_10, HEG2D/square_21_P_21_0_40, HEG2D/square_21_P_21_0_75
method: qmbl-gas-rounds liquid, three rounds of moves with second-order pair motion, trained and compared in strict double
prior: E-426, E-427, X-rounds-liquid-37, X-heg-window21 (rs 30, not touched here), audit/heg113/PRECISION.md
baseline: our 21-electron state at rs 5, feb32fbd; entries #594 -85416.7 +- 3.7, #39 -24498.8 +- 1.1, #16 -13496.4 +- 0.3
control: passed, the engine equals state.py to 6e-11 in log|psi| on 64 configurations of each state, and our own sampler agrees with both verifier samplers at all three densities
comparison: this state minus best open entry, uHa per electron, rs 10 -30.6 +- 3.8, rs 40 -13.7 +- 1.1, rs 75 -7.4 +- 0.3. The gate was 3 combined standard errors
retry: a new kind of term. rs 75 could also gain from a term that brings its tail index above 2
outcome: helped
evidence: own verifier run
evaluator: verify.py pair of jjoshua2/verifier 2.9.1, commit c33ce403, unmodified, both samplers, 65,536 samples each
artifacts: https://github.com/jjoshua2/open-problems/tree/3c3cb5b5575f8202af9d9ef60930d1ff5162f7c4/qmbl-gas-rounds/states/HEG2D, folders square_21_P_21_0_10, square_21_P_21_0_40 and square_21_P_21_0_75 (weights, training logs, checks/pair)
branch: claude-n09-heg2d-58-rs5-20261223
commit: 3c3cb5b5575f8202af9d9ef60930d1ff5162f7c4
pr: none, three new entries are prepared on submit-heg2d-21-P-21-0-{10,40,75}-rounds-liquid-20261230 and wait for M
---

**Question and conditions.** Does the three-round liquid that helped 37 and 58 electrons also beat the best open entries of the remaining 21-electron cells? One determinant, all spins alike, 518 trained numbers. The start values are scaled from our 21-electron state at rs 5 (rs 10), from our 37-electron state at rs 30 (rs 40) and from the new rs 40 state (rs 75). 60 Newton steps, 2,048 walkers, strict double (flags of b51bd649), the last 30 steps averaged. 4 CPU cores, JAX for the verifier.

**Attempts in order.** Energies in µHa per electron.

| State and evaluator pin | Sampler, seed | Requested / completed | Estimate ± SE | Gates and warnings |
|---|---|---|---:|---|
| rs 10, own sampler | drift moves | 32,768 / 32,768 | -85447.8 ± 1.1 | |
| rs 10, c33ce403 | all-electron, 771203 | 65,536 / 65,536 | -85448.10 ± 0.86 | passed, tails |
| rs 10, c33ce403 | one-electron, 418856 | 65,536 / 65,536 | -85446.46 ± 0.93 | passed, tails |
| rs 40, own sampler | drift moves | 32,768 / 32,768 | -24512.17 ± 0.15 | |
| rs 40, c33ce403 | all-electron, 390471 | 65,536 / 65,536 | -24512.49 ± 0.12 | passed, tails |
| rs 40, c33ce403 | one-electron, 652918 | 65,536 / 65,536 | -24512.39 ± 0.14 | passed, R-hat and tails |
| rs 75, own sampler | drift moves | 32,768 / 32,768 | -13503.67 ± 0.07 | |
| rs 75, c33ce403 | all-electron, 845120 | 65,536 / 65,536 | -13503.80 ± 0.07 | passed, R-hat and tails, error unreliable (index 1.7) |
| rs 75, c33ce403 | one-electron, 207339 | 65,536 / 65,536 | -13503.80 ± 0.08 | passed, R-hat, warm-up and tails, error unreliable (index 1.7) |

Pairs: -85447.34 ± 0.63 (1.3 errors apart), -24512.45 ± 0.09 (0.5) and -13503.80 ± 0.05 (0.01). These are research runs, not QMBL's.

Crowded starts (train/starts.py, 252 walkers, clusters of 4 to 21 squeezed to 0.6 to 0.12): at rs 10 and 40 all dissolve within 760 moves. At rs 75, 19 clusters squeezed to 0.12 still hold after 30,720 moves, at log|psi| -152 to -35 against 26 for ordinary positions, so less than exp(-120) of an ordinary weight each.

**Decision.** All three pass the gate and go in as new entries once M agrees. #594, #39 and #16 stay open. At rs 75 the quoted error is too small to trust to better than about 0.2, still far below the gain of 7.4. Not tested: a crystal start at rs 75, and whether a crystal form is lower there. That is the next test for that cell.
