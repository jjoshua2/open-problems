---
item: X-heg-split-replay
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: 0.002
gain: none
date: 2026-12-31
index_commit: 50c79f23b9369fbfb2767305c7a03f8a8ba924a5
system: HEG2D polarized triangular research torus N128 rs33 twists 10 and 11
method: Replay audit for 1024 and 4096 cycle signed chain splits
prior: X-heg-sharedC128, X-heg-shared128, Q-06
baseline: b3dec7d020772a2b74bc420965b907f93b491108. Original split checker required 1024 cycles. Repeat runner requests 4096.
control: Published 1024 split sums reproduced exactly. Known signed halves recovered for 4096, three truncations rejected. Full synthetic writer and exported fixture passed.
comparison: Enabled automatic 4096 split and deletion diagnostics, zero change to historical estimates. No new physics measurement.
retry: Check every real long run against its private bank. An invalid length or metadata mismatch must fail the repeat.
outcome: helped
evidence: audit
evaluator: CPU NumPy split audit in 9ee125e026a70e7ae0612a802832164910ef8adf. No scorer or new chains.
artifacts: https://github.com/jjoshua2/open-problems/blob/9ee125e026a70e7ae0612a802832164910ef8adf/research/heg-periodic-fields/dilation33/next.md#split-checks-on-the-longer-runs
branch: codex/heg-dilation33
commit: 9ee125e026a70e7ae0612a802832164910ef8adf
pr: none
---

**Check.** Launch index f7512d375f4598e1f9dfced7dd914e327d0c8084. [Audit](https://github.com/jjoshua2/open-problems/blob/9ee125e026a70e7ae0612a802832164910ef8adf/research/heg-periodic-fields/dilation33/audit_repeat.py) and [runner](https://github.com/jjoshua2/open-problems/blob/9ee125e026a70e7ae0612a802832164910ef8adf/research/heg-periodic-fields/dilation33/repeat33.sh) on CPU 16,18,20,26 nice 19. Approximate cost includes compact replay. Historical inputs have the original seeds and checksums. No fit, sampler, GPU, estimator substitution or PR.

| Attempt | Expected | Observed |
|---|---|---|
| Original [10](https://github.com/jjoshua2/open-problems/blob/9ee125e026a70e7ae0612a802832164910ef8adf/research/heg-periodic-fields/dilation33/data/directC10split.json) and [11](https://github.com/jjoshua2/open-problems/blob/9ee125e026a70e7ae0612a802832164910ef8adf/research/heg-periodic-fields/dilation33/data/directC11split.json) | All 8 × 1024 per twist, all fields | Exact numerical records, no flags for 10 and all four persist for 11 |
| Signed 8 × 4096 fixture | 5.5 and .5, all deleted differences 5 | Exact. Rejected 4095 and 1024 cycles and 7 chains |
| Perturbed 4096 fixture | Write a full split result including start and time checks | Passed. Combined historical and fixture .38 s, peak 61700 KiB |
| Fresh batch 1 prepare | New inputs hash, synthetic writer | Passed, fixture .27 s, peak 61960 KiB |
| Separate clean export | Historical hashes and compact arithmetic | [confirm.sh](https://github.com/jjoshua2/open-problems/blob/9ee125e026a70e7ae0612a802832164910ef8adf/research/heg-periodic-fields/dilation33/confirm.sh) passed |

**Decision.** Use the longer [repeat instructions](https://github.com/jjoshua2/open-problems/blob/9ee125e026a70e7ae0612a802832164910ef8adf/research/heg-periodic-fields/dilation33/next.md). Long production remains unrun. Passing the split checker validates arithmetic only. Preserve the C11 warning and the unresolved 128 ordering.
