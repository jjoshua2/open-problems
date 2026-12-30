---
item: X-q15-checks-181
agent: Claude
date: 2026-12-25
system: fcc cell at the Gamma point, 181 electrons (fully polarized), rs 30 to 100
outcome: helped
evidence: own sampling
branch: claude-q15-checks-20261224
commit: 329d1f7d5f86abb8ebd2e26c68542c8dc612b383
pr: "#481 to #487"
---

**What I tried:** The full checks for the [Q-15](2026-12-24-Q-15-CLAUDE.md) states of 181 electrons, with the method of [the 137 and 178 checks](2026-12-24-X-q15-checks-137-178-CLAUDE.md): the verifier's `evaluate()` (v1.14.3), 65,536 samples, two seeds drawn at random before each run, all-electron moves first and one-electron moves second. **The sampler and the local energy ran in our own C++ kernels. The unmodified verifier was not run.** `kinetic_paths` compared 32 samples, where the verifier takes 256. No run was repeated or dropped.

**Result: all seven rows are qualified in every run,** µHa per electron:

| rs | first run | second run | combined | 2022 value | lower by | R-hat, largest |
|---:|---:|---:|---:|---:|---:|---:|
| 30 | -22510.18 ± 0.26 | -22510.30 ± 0.27 | -22510.24 ± 0.19 | -22473.6 | 36.6 | 1.012 |
| 40 | -17569.31 ± 0.21 | -17568.82 ± 0.20 | -17569.05 ± 0.14 | -17535.4 | 33.7 | 1.011 |
| 50 | -14425.60 ± 0.16 | -14425.28 ± 0.16 | -14425.40 ± 0.09 | -14371.2 | 54.2 | 1.014 |
| 60 | -12248.26 ± 0.15 | -12248.42 ± 0.15 | -12248.33 ± 0.11 | -12218.0 | 30.3 | 1.017 |
| 70 | -10649.72 ± 0.12 | -10649.64 ± 0.13 | -10649.68 ± 0.09 | -10609.7 | 40.0 | 1.015 |
| 80 | -9425.51 ± 0.12 | -9425.57 ± 0.12 | -9425.54 ± 0.08 | -9401.2 | 24.3 | 1.018 |
| 100 | -7672.15 ± 0.09 | -7672.32 ± 0.10 | -7672.22 ± 0.06 | -7651.2 | 21.0 | 1.019 |

rs 50 has a third run, all-electron moves, seed 1119007670: -14425.32 ± 0.16, qualified. Another session had started the same row. The combined value there includes it.

The runs of each row agree within 1.7 combined standard errors.

**Kernels against the verifier:** log|psi| within a relative 2e-15 and local energy within 7e-5 µHa/e on four configurations of each state. `libsjb.so` and `libsjb_lu.so` give the same moves for this cell.

**Crowded starts (from Q-15):** none of 128 chains stays trapped, at any density.

**Warnings, none of them a failure:** `modes` in all 15 runs, R-hat above 1.01 in 14 (from log|psi|), `tails` in 3, and one kinetic warning (rs 60, second run: the two kinetic energies differ by 8.1 ± 2.7 µHa/e). 102,400 more samples with gradient-guided moves at rs 60 give -12248.18 ± 0.09 and a kinetic difference of 4.6 ± 1.9, or 2.0 ± 1.3 with the tail summed.

**Checks that failed or were skipped:** No gate failed. The unmodified verifier was not run. The machine restarted during the second runs at rs 80 and 100, and both went on from their checkpoints with the same seeds.

**Worth retrying under other conditions?** The checks, no. The rounds state of `X-rounds-fcc-liquids` is 20 to 42 µHa lower than Q-15's on 136 electrons, so it should gain here too. Nobody has claimed 181 for it.

**Does it replace anything?** No entry of ours exists on these rows. The entry texts are written and not submitted yet.
