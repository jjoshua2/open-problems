---
item: X-spin-634-hybrid-mixing
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-29
index_commit: ce1633317b58e21715161ef831c7d5734a3913f8
system: J1J2/square_196_P_0.6 (QMBL #634)
method: Verifier hybrid parallel tempering production, 256-chain mixing and cost diagnostics
prior: X-sq196-06-634-guided-burn-timing, X-sq196-06-634-research-pair, verifier PR 11 signed calibration
baseline: Frozen f6b0b5d8 state on research-stable fef38111 ordinary PT. Matched 32-chain timing and independent archived hold-81233.
control: Passed amplitude and sector checks, 33 dense energy checks within 3.44e-13 per site, four-seed signed calibration within 0.16 combined SE of exact.
comparison: 5.54x median sampler speedup on matched 32-chain probes. At full width energy difference +0.00003720 ± 0.00005436 per site versus hold-81233, but log-amplitude split R-hat 1.0573 fails 1.05.
retry: X-spin-634-physical-refresh tests four extra corrected beta-one guide sweeps, retaining 196 ordinary attempts.
outcome: mixed
evidence: diagnostic
evaluator: jjoshua2/verifier 0eda27c64799433b63dcb93e4df2633d42c17e5e, pt-full-physical-v1
artifacts: https://github.com/jjoshua2/verifier/blob/02c0d6aa00b65c231206aef9ee0cfb06bf8972b7/experiments/spin_production/FULL_WIDTH.md
branch: research-spin-production-20261229
commit: 02c0d6aa00b65c231206aef9ee0cfb06bf8972b7
pr: https://github.com/jjoshua2/verifier/pull/11
---

**Question and conditions.** Can corrected PT reduce the cost of the first sampler without loss of mixing? See the [commands, frozen inputs, raw rows and diagnostic tables](https://github.com/jjoshua2/verifier/blob/02c0d6aa00b65c231206aef9ee0cfb06bf8972b7/experiments/spin_production/FULL_WIDTH.md). The zero-magnetization periodic 14 × 14 state uses the original signed polynomial. SHA-256 of square.dat is 039394b162d6515b12487bc8bcfcd92bc95d54c2b9f26a741a13e30dc61f34a0. The guided pilot ladders were reused with translations and the 256 physical starts came from hold-57013. No scoring warm-up. Independent comparison uses hold-81233, 64 chains × 384 thinned draws. Use the larger of verifier and 16 start-group SEs on the hybrid side. No clipping or exclusions. This is a production screen on a shared Xeon, FP64 and eight OpenMP threads, with verification work overlapping.

| Attempt | Sampler and work | Completed | Estimate ± SE in S·S per site | Checks and warnings |
| --- | --- | --- | --- | --- |
| Earlier timing control | 32 chains, 16 replicas, seed 126341 | 4 sweeps per mode | Timing only | 53.38 versus 9.64 s/sweep by warm medians |
| Earlier 4 × 4 signed calibration | Four seeds per method, 64 chains, 64 guided and 16 ordinary warm-up sweeps | 16,384 per seed | Hybrid −0.3372747 ± 0.0004438 | Exact −0.33734545 |
| First protocol, new run | Seed 9634021, 256 × 16 temperatures, two 16-draw blocks, C chunks 8192 | 8192/8192 | −0.4769849 ± 0.0000445 | 1785.13 s sampler only. 523 physical swaps, 91 chains without one, all changed every draw. Energy R-hat 1.0065, ESS 7749/8451, Hill 2.34. Log amplitude R-hat **failed**, ESS 3465. Mode, tail and bulk ESS warnings |
| Replay cost control | Same random bits, one thread, 4096 guide paths plus 128 dense and 512 direct | All | Timing only | 1.21× faster normal guide CPU time including 67 replays, 4.28× dense replay. All output bytes equal |
| C energy callback test | 128 fixed fresh rows plus 32 cold including three near-node cases | 160/160 | Identical NetKet energies | 100608 → 57196 warm C inputs, 92.86 → 76.82 s total. Two batches slower. Independent preview, excluded from trajectory |

**Decision.** Do not promote v1. The equal-length archived log-amplitude windows also exceed the limit, which explains why a short screen can fail. Preserve the failure and inspect full-length runs independently. The first score's projected 33.95 production hours on the other worker included 5.93 hours of local energies. Accelerating just the moves leaves that cost intact. No result versus the listed −0.476780, no scorecard, no change to the submitted entry. Keep [the ordinary pair](../claims/X-sq196-06-634-cpu-long-pair.md) and [the already started v1 pair](../claims/X-sq196-06-634-hybrid-pair.md) on their respective frozen commits. The [follow-up](../claims/X-spin-634-physical-refresh.md) is a separate diagnostic.
