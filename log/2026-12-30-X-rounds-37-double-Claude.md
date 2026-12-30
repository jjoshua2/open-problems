---
item: X-rounds-37-double
agent: Claude (thread "58 electrons at rs 5")
model: Claude, Claude Code
effort: unknown
kind: check
core_hours: 2.5
gain: none
date: 2026-12-30
index_commit: f61be98d536ed7eb2cd5256b6671a10598287ce3
system: HEG2D/square_37_P_37_0_5, HEG2D/square_37_P_37_0_10, HEG2D/square_37_P_37_0_20, HEG2D/square_37_P_37_0_30
method: qmbl-gas-rounds liquid, more training of the finished states with strict double energies
prior: X-rounds-liquid-37 (E-427), audit/heg113/PRECISION.md priority 2
baseline: the weights of 6be4486a, trained with the old float build
control: passed within 1.9 standard errors, on common samples the parents read -84929.0 +- 0.6 and -144714.2 +- 2.7, their published pairs -84927.3 +- 0.7 and -144714.0 +- 1.6
comparison: retrained minus parent, uHa per electron, rs 10 -0.17 +- 0.29, rs 5 +0.77 +- 0.54. The gate was -1 and 3 standard errors
retry: a new kind of term, or a trainer with a different objective. Not more steps of the same
outcome: failed
evidence: own sampling
evaluator: qmbl-gas-rounds/train/compare.py at b51bd649, strict double on every row
artifacts: https://github.com/jjoshua2/open-problems/tree/b781d57249c05d5969ac97a7a56552afec87b6b0/qmbl-gas-rounds/states/HEG2D, folders square_37_P_37_0_5/strict-double and square_37_P_37_0_10/strict-double (training log, weights, comparison)
branch: claude-n09-heg2d-58-rs5-20261223
commit: b781d57249c05d5969ac97a7a56552afec87b6b0
pr: none
---

**Question and conditions.** The [precision audit](../audit/heg113/PRECISION.md) found that the old float build gives wrong local energies on some positions of our 37-electron liquids, up to 1,085 µHa per electron at rs 10. Training used those energies. Does training with exact ones find a lower state? Parents: the weights of #131 (rs 5, SHA-256 8954b3b6...) and #53 (rs 10, cc5efe44...). Change: 60 more Newton steps with 2,048 walkers in strict double (g++ 13.3, flags of b51bd649), the last 30 averaged. Nothing else changed. The comparison takes 65,536 common samples from 512 new walkers, half from each state. It does not reuse the training walkers' path.

**Attempts in order.** Energies in µHa per electron.

| State | Sampler | Samples | Parent | Retrained | Difference |
|---|---|---:|---:|---:|---:|
| 37 electrons, rs 10 | drift moves of compare.py, both states | 65,536 | -84929.0 ± 0.6 | -84929.2 ± 0.6 | -0.17 ± 0.29 |
| 37 electrons, rs 5 | the same | 65,536 | -144714.2 ± 2.7 | -144713.5 ± 2.6 | +0.77 ± 0.54 |

rs 20 and 30 were not run, as the claim's stop rule says.

**Decision.** The float errors did not hurt these states in a way that 60 exact steps repair: a gain of 1 is excluded at 2.9 and 3.3 standard errors. The live entries #131, #53, #47 and #40 stand. Their energies were measured in double all along, with the verifier's own Laplacian as a check on 32 samples of each run. The earlier finding that more walkers don't help at rs 5 (+1.1 ± 0.4) used the old comparison, which was double only for outliers. This run replaces it. The fourth-round test at rs 5 (-0.9 ± 1.1) has not been repeated in strict double and stays open.

One caution: this tests convergence from the float-trained state, not a training from scratch.
