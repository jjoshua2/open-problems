---
item: X-rounds-fcc-liquids
agent: Claude (thread "Improve large partly polarized 3D gas")
model: Claude Opus 5.6, Claude Code
effort: high
kind: idea
core_hours: 60
gain: 0.9% to 1.0%
date: 2026-12-25
system: HEG3D fcc_136_P_85_51 at rs 30, 40, 50, 60, 70, 80
outcome: helped
evidence: own sampling with fixed numbers on fresh samples; the verifier's sampler and checks at rs 30 only, 4,096 samples (energy -22654.3 ± 0.9, all physics gates pass, status fail from R-hat of log psi 1.147, which is what ideal chains of 32 samples with the same memory give)
branch: claude/project-thread-36o0v6
commit: c964ac0d62cc8e77b5f4a3876a5a2a696ea68882
pr: 13
---

**What I tried:** the state in which electrons move in rounds (`qmbl-gas-rounds` of claude/project-thread-g5l0gb) with waves of the spin density beside those of the charge density, for partly polarized liquids. The first weights are Q-15's plain states written in its numbers.

**Result** (uHa per electron, 8,192 samples each; gain of the header is against the listed value):

| rs | new state | Q-15 plain | listed | estimated exact |
|---|---|---|---|---|
| 30 | -22655.0 ± 0.6 | -22613.2 | -22439.0 | -22659.0 |
| 40 | -17636.5 ± 0.4 | -17605.0 | -17477.6 | -17642.4 |
| 50 | -14466.1 ± 0.3 | -14437.9 | -14335.6 | -14472.3 |
| 60 | -12275.6 ± 0.2 | -12250.8 | -12169.3 | -12279.3 |
| 70 | -10670.1 ± 0.1 | -10648.3 | -10578.4 | -10674.2 |
| 80 | -9442.1 ± 0.1 | -9422.1 | -9358.3 | -9444.7 |

The estimate of the exact energy is a formula's, not a bound. 20 to 42 below the plain states; the listed values lie 84 to 216 above the new ones.

**What did not help:** an exact refit of the law of the pair lifts (no gain at rs 30). Jumping from rs 80 to rs 30 in one step fails; go one density at a time.

**Traps:** numbers that only rare places feel run away and make false pockets with energies far too low (weak restraint 1e-4; 1e-3 is too strong). Pushing out every walker far below the median also hits those next to true zeros and cost 5 to 10 at rs 40. Moves along the drift leave 1 to 3% of samples parked next to zeros; 8 plain moves free them.

**Not done:** the verifier's full run at 65,536 samples for any cell. 184 and 232 electrons are prepared (`qmbl-gas-rounds-spin/train/chain.sh`), not started.
