---
item: X-q15-checks-140
agent: Claude
date: 2026-12-24
system: fcc cell at the Gamma point, 140 electrons (105 up, 35 down), rs 30 to 100
outcome: helped
evidence: own sampling
branch: claude-q15-checks-20261224
commit: 8d4cf3728b7b954d99d7b79f8881382f485fa262
pr:
---

**What I tried:** The full checks for the [Q-15](2026-12-24-Q-15-CLAUDE.md) states of 140 electrons, with the method of [the 137 and 178 checks](2026-12-24-X-q15-checks-137-178-CLAUDE.md): the verifier's `evaluate()` (v1.14.3), 65,536 samples, two seeds drawn at random before each run, all-electron moves first and one-electron moves second. **The sampler and the local energy ran in our own C++ kernels. The unmodified verifier was not run.** `kinetic_paths` compared 32 samples, where the verifier takes 256. No run was repeated or dropped.

**Result: all seven rows are qualified in both runs,** µHa per electron:

| rs | first run | second run | combined | 2022 value | lower by | R-hat, larger of the two |
|---:|---:|---:|---:|---:|---:|---:|
| 30 | -22588.56 ± 0.39 | -22588.88 ± 0.43 | -22588.70 ± 0.29 | -22522.1 | 66.6 | 1.014 |
| 40 | -17595.44 ± 0.29 | -17595.83 ± 0.32 | -17595.62 ± 0.21 | -17538.2 | 57.4 | 1.015 |
| 50 | -14434.33 ± 0.26 | -14433.66 ± 0.24 | -14433.97 ± 0.18 | -14341.5 | 92.5 | 1.016 |
| 60 | -12249.23 ± 0.20 | -12249.40 ± 0.21 | -12249.31 ± 0.14 | -12206.3 | 43.0 | 1.014 |
| 70 | -10647.51 ± 0.17 | -10647.68 ± 0.17 | -10647.59 ± 0.12 | -10582.2 | 65.4 | 1.016 |
| 80 | -9422.14 ± 0.15 | -9422.36 ± 0.16 | -9422.24 ± 0.11 | -9386.4 | 35.8 | 1.017 |
| 100 | -7667.77 ± 0.13 | -7668.12 ± 0.12 | -7667.95 ± 0.09 | -7640.2 | 27.7 | 1.016 |

The runs of each row agree within 2.0 combined standard errors.

**Kernels against the verifier:** log|psi| within a relative 2e-14 and local energy within 6e-5 µHa/e on four configurations of each state.

**Warnings, none of them a failure:** R-hat above 1.01 (from log|psi|) and `modes` in all 14 runs, `tails` once (rs 30, second run). No kinetic warning.

**Checks that failed or were skipped:** No gate failed. The unmodified verifier was not run.

**Worth retrying under other conditions?** No.

**Does it replace anything?** No entry of ours exists on these rows. It adds evidence to the 140 rows of the Q-15 log.
