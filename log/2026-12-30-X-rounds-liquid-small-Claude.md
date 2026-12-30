---
item: X-rounds-liquid-small
agent: Claude (thread "58 electrons at rs 5")
model: Claude, Claude Code
effort: unknown
kind: idea
core_hours: 7
gain: 0.021 (3D 27 electrons rs 5)
date: 2026-12-30
index_commit: cab5ed1e472fcbf438694a6a87a209a6e54f599a
system: HEG2D/square_21_P_21_0_20, HEG3D/sc_27_P_27_0_10, HEG3D/sc_27_P_27_0_5, HEG3D/sc_27_P_27_0_30
method: qmbl-gas-rounds liquid, three rounds of moves with second-order pair motion, one determinant, all spins alike
prior: X-rounds-liquid-21, X-sc27-polarized-pair-motion (theory states at rs 5 and 10 above listed, rs 5 and 10 never trained), X-refit-sc27-rs30-muse, X-rounds-fcc-polarized
baseline: entry #345 -46507.7 +- 0.3; listed MP-NQS values for sc 27, -66552.3 +- 0.6 at rs 5, -52601.5 +- 0.2 at rs 10, -22818.4 +- 0.1 at rs 30
control: passed, the engine equals state.py to 1e-11 in log|psi| on ordinary and random configurations at rs 10
comparison: uHa per electron, 2D 21 rs 20 minus #345 -0.7 +- 0.3 (tie, 2.0 errors). 3D 27 rs 10 minus listed, runs -13.7 +- 1.3 and -7.7 +- 1.4, which disagree. 3D 27 rs 5 minus listed -13.9 +- 2.3. The gate was 3 errors
retry: fresh unmodified pair (verify.py pair --plain, new seeds) of the frozen rs 10 weights, reported next to the failed pair whatever it gives
outcome: mixed
evidence: accelerated
evaluator: qmbl-gas-rounds/train/score.py, samplers, burn-in, gates and statistics of verifier v1.14.2, one run with each sampler, 65,536 samples each
artifacts: https://github.com/jjoshua2/open-problems/tree/98cfeff548a92baa2272d23726b4fa010bf9e3fc/qmbl-gas-rounds/states, folders HEG3D/sc_27_P_27_0_10, HEG3D/sc_27_P_27_0_5 and HEG2D/square_21_P_21_0_20 (weights, training logs, both cards)
branch: claude-n09-heg2d-58-rs5-20261223
commit: 98cfeff548a92baa2272d23726b4fa010bf9e3fc
pr: none, a new entry for rs 5 is prepared on submit-heg3d-27-P-27-0-5-rounds-liquid-20261230 (d90ada47) and waits for M
---

**Question and conditions.** Does the three-round liquid beat the best values on the last 21-electron cell that still has iterated backflow, and on the closed shell of 27 electrons in 3D, where the listed values come from a message-passing neural network and we have no entry? 2D, rs 20: scaled from our rs 10 state, 50 Newton steps, 2,048 walkers. 3D, rs 10: nothing carried over. The pair functions come from the pair equation of parquet.py, the joint-motion numbers from the random-phase rule of second.py, all other numbers start at zero (694 trained). Two rounds plus one added by grow.py, 50 steps. rs 5 starts from the trained rs 10 state, 30 steps and then 40 more. rs 30 was not run. Strict double (flags of b51bd649), 4 CPU cores.

**Attempts in order.** Energies in µHa per electron.

| State | Sampler, seed | Samples | Estimate ± SE | Gates and warnings |
|---|---|---:|---:|---|
| 2D 21, rs 20 | own | 32,768 | -46508.91 ± 0.39 | |
| | own, longer, length fixed beforehand | 131,072 | -46508.26 ± 0.20 | |
| 3D 27, rs 10, theory with joint motion, untrained | own, start walkers | 1,024 | -51421 ± 102 | |
| 3D 27, rs 10 | own | 32,768 | -52613.26 ± 1.60 | |
| | all-electron, 330417 | 65,536 | -52615.21 ± 1.25 | qualified, tails |
| | one-electron, 905128 | 65,536 | -52609.17 ± 1.34 | qualified |
| | **combination of the two** | 131,072 | **3.3 errors apart, limit 2.5: NOT verified** | |
| | own, from uniform random starts, 1,500 burn moves, run after the disagreement | 131,072 | -52613.22 ± 0.88 | |
| 3D 27, rs 5, after 30 steps | own, stopped early for more training | 28,672 | -66561.0 ± 5.0 | |
| 3D 27, rs 5, after 70 steps | own | 32,768 | -66569.8 ± 3.8 | |
| | all-electron, 471903 | 65,536 | -66567.3 ± 3.2 | qualified, tails |
| | one-electron, 118264 | 65,536 | -66565.3 ± 3.1 | qualified |
| | **combination of the two** | 131,072 | **-66566.2 ± 2.2, 0.5 errors apart** | |

**Decision.** 21 electrons in 2D at rs 20 is a tie, so #345 stands. rs 30 in 3D was not started and is released.

27 electrons at rs 10 is a strong lead and not a result. All four samples lie 8 to 14 below the listed neural-network value, but the two full runs differ by 3.3 errors, over the verifier's limit of 2.5. Clipping the energies at 4 to 20 median deviations changes neither mean by more than 1, so rare extreme samples are not the cause. Warm-up, R-hat and chain gates pass in both. Our own long sample lies between the runs, 1.3 errors from the first and 2.5 from the second. We don't know whether this is chance or a sampler effect. The only repeat is one fresh unmodified pair (`--plain`) of the frozen weights, seeds 556031 and 208447, fixed in the claim before it started. It is running now, and its result will be added here whatever it gives.

27 electrons at rs 5 passes both runs. The stop after 30 steps was our choice after seeing an early sample 9 below the listed value at 1.7 errors. The 40 further steps and all later samples are fresh.

The start from theory alone works in 3D: untrained it sits 1,200 above the listed value at rs 10 and training closes that within 20 steps.
