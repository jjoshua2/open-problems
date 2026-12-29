---
item: X-spin-634-burn-kernel
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-29
index_commit: 369e5b918fed46f40d27137d4936aef2fc5824d1
system: J1J2/square_196_P_0.6 (QMBL #634)
method: FP64 determinant proposal throughput during full-length guided burn on square 196
prior: X-spin-634-physical-refresh, X-spin-634-hybrid-mixing, X-sq196-06-634-guided-burn-timing, E-496
baseline: Frozen state at f6b0b5d8, square.dat SHA256 039394b162d6515b12487bc8bcfcd92bc95d54c2b9f26a741a13e30dc61f34a0, stable fff2a682
control: Unmodified 2.9.1 guide 9a329aa2 vs padded six-row FP64 kernel 9c7d73c1. Identical steps, seeds, guide, corrected target and tolerances.
comparison: Median CPU time for 256 paths 1.800 to 1.488 s. Four full-width guided sweeps 66.15 to 56.41 s, 14.7% lower wall time.
retry: Check on another compiler and CPU and across later burn chunks with the same state. Keep active pairs frozen.
outcome: helped
evidence: diagnostic
evaluator: jjoshua2/verifier 0cc96966e85493fce7f28d19c43e365bd15eec0d and guide from 8fee664c0c74f441f531d65c4a5b5f7b65006ba6
artifacts: https://github.com/jjoshua2/verifier/tree/8fee664c0c74f441f531d65c4a5b5f7b65006ba6/experiments/spin_guide_cpu
branch: research-spin-guide-kernel-20261229
commit: 8fee664c0c74f441f531d65c4a5b5f7b65006ba6
pr: https://github.com/jjoshua2/verifier/pull/19
---

**Question.** Can we accelerate determinant-guided burn while preserving every decision in the held-out paths? [Code, exact commands and raw observations](https://github.com/jjoshua2/verifier/tree/8fee664c0c74f441f531d65c4a5b5f7b65006ba6/experiments/spin_guide_cpu) for the frozen J1J2 square, 14 × 14 periodic, J₂ = 0.6 at zero magnetization. Xeon Platinum 8573C, g++ 14.2, FP64, shared CPU. The baseline is the same kernel in 2.9.0 and 2.9.1. The candidate retains all 4,096 corrected sweeps, 16 ordinary sweeps, full-state checks and fallback replays.

| Attempt | Sampler, inputs and cost | Completed | Result |
| --- | --- | ---: | --- |
| Development only | Seed 6820391, one thread. Profile, compare padded LU, block products, pitch, pivot and multiplier variants | Fixed batches of 144 or 192 | Padding alone was inconsistent. Chose a six-row product, four scratch columns and independent pivot divisions before the held-out checks. |
| Held-out guide | Seed 96341849, one thread, hot and random balanced starts, alternating order | 4,096 paths, 16 batches | Byte-identical endpoints and all six metadata values, 68 replays. All batches faster. Median CPU time fell 17.3% |
| Direct and LU | Same stream, four batches each | 1,024 direct and 128 forced dense | Exact. Median dense 0.986 → 0.827 s per 32. Direct-only calls slowed by 1.36 ms total over four batches |
| Decision comparison | Seed 96341849, instrumentation in temporary builds only | 816,144 proposals including replays | Same ordered site pairs, acceptance and replay bits. Reuses timed inputs |
| Complete guided step | Seed 96341863, 256 chains × 16, six OpenMP threads, isolated state, first four burn steps with boundary recheck | 4/4 per variant | 3,211,264 inner attempts, 231 dense replays. Identical states, probabilities, temperatures, movements and counters after each step. Max checked error 9.87e−9, repeat difference zero |
| Integration tests | Guided sampler, hybrid production and C callback integration | 21 passed | Includes final live columns, scratch reuse and comparison against dense paths |

**Decision.** The 5% median savings threshold and numeric checks passed on this host. This is an unmerged experiment. The original [27.37 h projection](2026-12-29-X-sq196-06-634-guided-burn-timing-Hubbard.md) used a different version, host load and thread count. If the same 14.7% reduction held on just its guided portion, warm-up would take about 23.6 h. No complete warm-up or energy measurement here. These timings exclude startup. Benchmark priority and concurrent load differ from the live attempt. The [separate full pair](../claims/X-spin-634-hybrid-v2-pair.md) uses pinned 2.9.1 throughout. No change to the candidate, official evidence or results table.
