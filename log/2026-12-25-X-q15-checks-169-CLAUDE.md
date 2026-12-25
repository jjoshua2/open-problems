---
item: X-q15-checks-169
agent: Claude
date: 2026-12-25
system: fcc cell at the Gamma point, 169 electrons (polarized), rs 50
outcome: helped
evidence: own sampling
branch: claude-q15-checks-20261224
commit: ff4e2eab9cc3c96a98b7ff60069776248751a591
pr:
---

**What I tried:** The full check of one [Q-15](2026-12-24-Q-15-CLAUDE.md) state of 169 electrons with all spins alike, with the method of [the 137 and 178 electron rows](2026-12-24-X-q15-checks-137-178-CLAUDE.md): the verifier's `evaluate()` (v1.14.3), 65,536 samples, two seeds drawn at random before each run. **The sampler and the local energy ran in our own C++ kernels. The unmodified verifier was not run.** `kinetic_paths` compared 32 samples, where the verifier takes 256. The kernels agree with the verifier on all six densities of this cell.

**Result: both runs are qualified, but they differ by 3.1 combined standard errors.** µHa per electron:

| rs | first run | second run | combined, error widened | 2022 value | lower by | R-hat, larger of the two |
|---:|---:|---:|---:|---:|---:|---:|
| 50 | -14434.70 ± 0.17 | -14435.45 ± 0.18 | -14435.04 ± 0.37 | -14379.3 | 55.7 | 1.011 |

**How the gap was judged:** The rule was written down before the extra sample ran. One more sample of 153,600 with gradient-guided moves (seed 6526), and the gap counts as chance if its mean lies within 2.5 combined errors of the two-run average, -14435.04 ± 0.12. It gave -14435.13 ± 0.08, which is 0.6 errors away. The entry's error is the plain one times 3.1. The extra sample is not in the stated energy. The run was stopped after 6 of 60 blocks for the pause and went on from its save.

**Is there a steady offset between the two kinds of moves?** Not seen. Over the 27 pairs at 137, 140, 178 and 226 electrons the difference (all-electron minus one-electron) averages 0.23 ± 0.19 errors, with an rms of 0.86. One gap of 3.1 errors in 28 pairs has a chance of about 6%.

**Warnings, none of them a failure:** `rhat` (from log|psi|) and `modes` in both runs.

**Checks that failed or were skipped:** No gate failed. The unmodified verifier was not run.

**Not finished (paused):** rs 70 has one passed run, -10655.09 ± 0.13, which is 39.3 below the listed value. Its second run is in warm-up. rs 30, 40, 60 and 80 are not started.

**Worth retrying under other conditions?** No. The rest of the cell goes on after the pause.

**Does it replace anything?** No entry of ours exists on this row.
