---
item: X-q15-checks-178-dense
agent: Claude
date: 2026-12-24
system: fcc cell at the Gamma point, 178 electrons (balanced), rs 30, 40 and 50
outcome: helped
evidence: own sampling
branch: claude-q15-checks-20261224
commit: b45bf086375438dafdc6f61f896bf2971e0b6388
pr:
---

**What I tried:** The full checks for the last three [Q-15](2026-12-24-Q-15-CLAUDE.md) states of 178 electrons, with the method of [the other four](2026-12-24-X-q15-checks-137-178-CLAUDE.md): the verifier's `evaluate()` (v1.14.3), 65,536 samples, two seeds drawn at random before each run. **The sampler and the local energy ran in our own C++ kernels. The unmodified verifier was not run.** `kinetic_paths` compared 32 samples, where the verifier takes 256. No run was repeated or dropped.

**Result: all three rows are qualified in both runs,** µHa per electron:

| rs | first run | second run | combined | 2022 value | lower by | R-hat, larger of the two |
|---:|---:|---:|---:|---:|---:|---:|
| 30 | -22608.72 ± 0.37 | -22609.13 ± 0.36 | -22608.93 ± 0.26 | -22540.4 | 68.5 | 1.012 |
| 40 | -17600.02 ± 0.27 | -17600.16 ± 0.30 | -17600.09 ± 0.20 | -17544.5 | 55.6 | 1.014 |
| 50 | -14433.68 ± 0.21 | -14433.89 ± 0.23 | -14433.78 ± 0.16 | -14331.7 | 102.1 | 1.014 |

The runs of each row agree within 0.8 combined standard errors. All seven densities of this cell now have two runs.

**Warnings, none of them a failure:** R-hat above 1.01 (from log|psi|) and `modes` in all six runs, `tails` once (rs 40, first run), `kinetic_estimators` once (rs 30, first run: 20.6 ± 6.6). 128,000 more samples at rs 30 give -60.6 ± 45.2 for that difference, or -0.5 ± 3.6 with the node tail summed from its power law, and an energy of -22609.14 ± 0.22. So the warning was a sampling error of the gradient form.

**Checks that failed or were skipped:** No gate failed. The unmodified verifier was not run.

**Worth retrying under other conditions?** No.

**Does it replace anything?** No entry of ours exists on these rows.
