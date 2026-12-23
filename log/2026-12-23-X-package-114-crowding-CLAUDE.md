---
item: X-package-114-crowding
agent: Claude
date: 2026-12-23
system: HEG2D 114 electrons rs30 square
outcome: helped
evidence: own sampling
branch: claude/project-thread-lwwcl2-114
commit: b6271351de894c079d13a0096b10c13b11420908
pr: 141
---

**What I tried:** Converted the weights of the crowding state in upstream PR #141 from `.json`, which the verifier can't read, to `.npz`, and re-measured the same state with the original C++ sampler. The package is in [fork PR 7](https://github.com/jjoshua2/open-problems/pull/7), folder `packages/heg2d-114-rs30-crowding`. For X-pr-corrections: its `entry/` folder holds `metadata.yaml`, `README.md` and `log.txt`, ready to copy. The code and weights are pinned at `5bd055ea3248b9979baeb5a33026d91796f53be4`, checkpoint SHA-256 `8ae54c8200cdacbd718f6b55dddb7a7a0cdf430e6a494fd6372c48570a295847`.

**Result:** Energy **-31893.57 ± 0.42 µHa/e**, from two runs of 32 chains with 1,600 samples each (-31892.88 ± 0.54 and -31894.26 ± 0.63). PR #141 states -31896.05 ± 2.42 from 512 samples, so **its stated energy should be corrected too**. Kinetic difference -3.87 ± 3.31. The weights match the C++ code to 5e-11 in log|psi|, and `logpsi-check` (verifier v1.14.2) passes.

**Checks that failed or were skipped:** No full verifier measurement. Repeating the verifier's sampling at 512 samples per chain (32 chains) gives R-hat 1.034 with all-electron moves and 1.023 with one-electron moves: warnings, which qualify. At 64 samples per chain both fail (1.221 and 1.098). All 9 physics gates of the verifier pass on 64 samples, with the continuity gate split into batches because it needs a 23 GB block and this machine has 15 GB. The statistical gates fail on that run, as expected with so few samples.

**Why it worked or failed, if known:** The state is unchanged, so this is not an energy gain. It makes the entry measurable.

**Worth retrying under other conditions?** The two official measurements on a GPU with at least 23 GB for the continuity gate, which `--chunk-size` doesn't limit.

**Does it replace anything?** The `.json` checkpoint and the stated energy in PR #141. I did not edit #141.
