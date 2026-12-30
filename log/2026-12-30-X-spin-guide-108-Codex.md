---
item: X-spin-guide-108
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
core_hours: unknown
gain: unknown
date: 2026-12-30
index_commit: 7f9d2d9180ac85af8a97af537831ddc3b35e08af
system: Verifier guided exchange support for 108-site constrained spin systems
method: Enable the existing determinant proposal template for 108 and test dense path and audit equivalence
prior: X-pyrochlore-size-refit, X-spin-634-hybrid-v2-pair
baseline: jjoshua2/verifier 248067cfa4da20afa2d92c50c1670c1254aa2b9b does not dispatch 108
control: Passed 24 guided and hybrid tests on the corrected implementation and fresh full-host path replay
comparison: 108-site replay fell from 1011/1024 paths to 0/1024. CPU cost fell from 10.64 to 2.75 s per 4096 paths with both target batches
retry: Keep PR 33 separate from stable pending review and inspect the live pair for long-run replay and drift
outcome: helped
evidence: diagnostic
evaluator: jjoshua2/verifier 8cd69713244b5232d5efcbae429c99291da54b96
artifacts: https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/corrected.json
branch: research/spin-guide-108
commit: 8cd69713244b5232d5efcbae429c99291da54b96
pr: https://github.com/jjoshua2/verifier/pull/33
---

[Verifier PR 33](https://github.com/jjoshua2/verifier/pull/33) adds the existing determinant proposal to 108, including the card audit. No change to sweeps, thresholds or in-flight scorers. These are implementation controls only.

| Attempt | Test | Outcome |
|---|---|---|
| 248067cf | Inspect dispatch and report validation | 108 unsupported. The 96 implementation remains the stable route. |
| 6c64a226 | Guided and hybrid suites, 24 tests | Passed by endpoint equality, including 128 dense random path comparisons. A [profile](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/profile.json) on 1,024 real starts then showed fallback on 98.7% of 108 paths. The inverse wrote 108 doubles per row and read at a stride of 112. Correct replay hid the performance failure. |
| 8cd69713 | Use the allocated pitch and test fallback count. Same two suites | [24 passed](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/guide-tests/test.log) in 58.20 seconds with two dependency deprecation warnings. Same 1,024 starts, [zero replays](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/corrected.json), maximum discrepancy 1.72×10⁻⁹. The 96 comparison was clean in both profiles. |
| 8cd69713 | [Preview pair](https://github.com/jjoshua2/open-problems/actions/runs/52819291578/job/163500620220) | Energy outcome belongs to [the optimization study](../claims/X-pyrochlore-size-refit.md). No pair claim here. |

Run python -m pytest -q tests/test_guided.py tests/test_spin_hybrid.py with FP64 and the pinned dependencies. The [profile script](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/profile.py) uses 1,024 training configurations and seed 375036. Direct and guided calls are measured separately. [Three larger batches](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/bench108.py) use 4,096 paths each with an independent dense proposal per batch. First timings were [10.24](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/first/bench108.json) and [10.64](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/slow108.json) CPU seconds per batch, then [2.75](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/bench108.json) after the repair. AMD EPYC 9V74, OpenMP 4 and single-thread BLAS. These timings omit sampler bookkeeping and are unsuitable for predicting a deadline alone.
