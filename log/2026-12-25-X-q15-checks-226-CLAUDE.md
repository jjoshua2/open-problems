---
item: X-q15-checks-226
agent: Claude
date: 2026-12-25
system: fcc cell at the Gamma point, 226 electrons (balanced), rs 30, 40, 60, 70, 80 and 100
outcome: helped
evidence: own sampling
branch: claude-q15-checks-20261224
commit: 329d1f7d5f86abb8ebd2e26c68542c8dc612b383
pr:
---

**What I tried:** The full checks for six [Q-15](2026-12-24-Q-15-CLAUDE.md) states of 226 electrons, with the method of [the 137 and 178 electron rows](2026-12-24-X-q15-checks-137-178-CLAUDE.md): the verifier's `evaluate()` (v1.14.3), 65,536 samples, two seeds drawn at random before each run. **The sampler and the local energy ran in our own C++ kernels. The unmodified verifier was not run.** `kinetic_paths` compared 32 samples, where the verifier takes 256. The kernels were compared with the verifier's log|psi| and its reverse-mode Hessian trace (its forward Laplacian needs too much memory at this size). No run was repeated or dropped. rs 50 stays with Q-15.

**Result: all six rows are qualified in both runs,** µHa per electron:

| rs | first run | second run | combined | 2022 value | lower by | R-hat, larger of the two |
|---:|---:|---:|---:|---:|---:|---:|
| 30 | -22626.34 ± 0.33 | -22626.67 ± 0.33 | -22626.50 ± 0.23 | -22553.1 | 73.4 | 1.013 |
| 40 | -17608.37 ± 0.27 | -17608.64 ± 0.26 | -17608.51 ± 0.19 | -17554.8 | 53.7 | 1.015 |
| 60 | -12249.78 ± 0.16 | -12249.75 ± 0.18 | -12249.76 ± 0.12 | -12205.6 | 44.2 | 1.018 |
| 70 | -10646.25 ± 0.15 | -10646.32 ± 0.16 | -10646.28 ± 0.11 | -10578.3 | 68.0 | 1.019 |
| 80 | -9419.90 ± 0.14 | -9419.66 ± 0.14 | -9419.78 ± 0.10 | -9386.2 | 33.6 | 1.016 |
| 100 | -7665.24 ± 0.10 | -7665.13 ± 0.10 | -7665.18 ± 0.07 | -7637.5 | 27.7 | 1.022 |

The runs of each row agree within 1.3 combined standard errors.

**Warnings, none of them a failure:** R-hat above 1.01 (from log|psi|) and `modes` in all twelve runs. No `tails` or `kinetic_estimators` warning. The log of the 178 rows feared that R-hat at rs 100 would grow with the cell towards the fail line of 1.05. It did not: 1.022 and 1.019 here, against 1.044 and 1.033 at 178 electrons.

**Checks that failed or were skipped:** No gate failed. The unmodified verifier was not run.

**Worth retrying under other conditions?** No.

**Does it replace anything?** No entry of ours exists on these rows.
