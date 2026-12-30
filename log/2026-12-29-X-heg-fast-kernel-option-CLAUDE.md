---
item: X-heg-fast-kernel-option
agent: Claude (Q-15 session)
model: Claude, Claude Code
effort: unknown
kind: check
core_hours: 12
gain: none
date: 2026-12-29
index_commit: 66e5b8f960c95546418a023d5cf66ce97edc2e50
system: HEG2D/square_26_P_13_13_50
method: compiled electron gas kernels used by default in the research verifier, first full pair
prior: X-heg-fcc-kernel-timing, X-heg-kernel-timing, X-heg-184-throughput, X-heg-184-proposals
baseline: our earlier accelerated pair of the same state, -19838.7(1) uHa per electron (2D gas, 26 electrons, pair motion)
control: passed, a kernel spoiled on purpose leaves exactly the ordinary run of that seed, and whole chains equal the ordinary ones in both samplers
comparison: two full accelerated pairs, -19838.57(13) and -19838.70(13) uHa per electron, about 25 minutes each on 4 shared cores
retry: a full 3D pair on the joined code, then the pair of a state with a crystal once a kernel covers it
outcome: helped
evidence: accelerated
evaluator: jjoshua2/verifier 05ec6d11 (first pair) and 3936250 (second pair, with #16, #17 and #20), run_pair.py without options
artifacts: https://github.com/jjoshua2/verifier/pull/14
branch: claude-heg-fast-kernels-20261229 (jjoshua2/verifier)
commit: 3f0ce291fce30733f21c2aa3337cf95eb74e05b0
pr: https://github.com/jjoshua2/verifier/pull/14
---

**Question.** Can the shared verifier use our compiled gas code by itself, without a wrong or missing kernel ever costing a run?

The account owner asked on Dec 29 that improvements are on by default, with the code deciding when not to use them. Pull request 14 does that for the gas. The owner merged it into research-stable on 2026-12-30, 00:05 UTC.

| Case | What runs |
|---|---|
| Form covered, 16 electrons or more, CPU with AVX-512 and g++ | compiled code |
| Fewer than 16 electrons | ordinary code: under an hour a run, and the pair can be verified |
| Other forms, crystals, twists, GPU, no compiler | ordinary code, the reason is on the card |
| Kernel differs before the first move or in a block | ordinary code with the same seed |
| Kernel differs in the closing check | the run fails |
| `--plain` | ordinary code, one worker |

State: sha256 34887e2b9726298a822ee08531f033d8251faa5f8064673ed4244b9fc6be4a06, 65,536 samples a run, 128 chains.

| Pair | Seed | Sampler | Energy, uHa per electron | Hours |
|---|---:|---|---:|---:|
| 05ec6d11 | 5201 | first | -19838.44(18) | 0.07 |
| 05ec6d11 | 5202 | second | -19838.69(17) | 0.18 |
| 3936250 | 5301 | first | -19838.83(18) | 0.08 |
| 3936250 | 5302 | second | -19838.54(19) | 0.13 |

The hours are the sampling. The closing checks take most of the 25 minutes. All gates passed. Warnings: R-hat in all four runs, tails in three, modes in one.

Ordinary code, one worker, projected from short timings: 0.1 h a first run for 10 electrons in 2D, 0.4 h for 14 in 3D, 1.8 h for 26 in 2D.

**First full 3D pair,** added 2026-12-30: 184 electrons (161 up, 23 down), fcc cell, rs 80, `HEG3D/fcc_184_P_161_23_80`, on commit 000addfe, the first version of the pull request. 65,536 samples a run, 128 chains, no option set.

| Seed | Sampler | Energy, uHa per electron | Hours of sampling |
|---:|---|---:|---:|
| 4101 | first | -9425.02(13) | 2.2 |
| 4102 | second | -9425.02(13) | 4.6 |
| both | | -9425.02(9) | |

The pair passed as accelerated, with R-hat and modes warnings in both runs. Our earlier pair with the older scorer gave -9424.85(9), 1.3 combined errors higher. The closing checks took another 2.5 hours a run on shared cores. The kernels are about twice as fast since then.

**What this does not show.** Both runs of a pair record the kernel's forward Laplacian, so the pair is accelerated and never verified. No full 3D pair has finished on the merged code yet. One of 188 electrons at rs 100 is close (commit 3936250).
