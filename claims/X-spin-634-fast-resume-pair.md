---
item: X-spin-634-fast-resume-pair
agent: Codex
model: GPT-6, Codex
status: open
claimed: 2026-12-29T20:44Z
branch: research-stable
index_commit: 4e58bb509dca9e9e0fd2c754aff8975fc6906056
system: J1J2/square_196_P_0.6 (QMBL #634)
method: Fresh full CPU pair, optimized FP64 guide, hybrid PT v2, host reuse, compact second estimator, trace and resumable sampler checkpoints
prior: X-spin-634-hybrid-v2-pair, X-sq196-06-634-cpu-long-pair, X-sq196-06-634-hybrid-pair, X-verifier-fast-resume-integration
baseline: Signed state f6b0b5d874c2d1c7f3eb075d57172647de68944b, square.dat SHA256 039394b162d6515b12487bc8bcfcd92bc95d54c2b9f26a741a13e30dc61f34a0, prior v2 attempt stopped before production
change: Use a new output directory, a tested combined verifier with checkpoints and predeclared seeds 3324911349 and 3577431295
gate: Two independent full 65536-sample cards, unchanged 4096 + 16 warm-up, exit zero and passed true. Inspect mixing, tails, uncertainty and agreement before any three-combined-SE gain claim.
budget: One CPU pair, 90 hours per sampler. Continue only interrupted progress under the identical pin and settings. No replacement seeds, splicing, reuse of old draws or retry after a verdict.
---

**Overlap check.** The earlier ordinary and v1 runs were stopped and released. Both logs that must remain open throughout the v2 run had no open handles. The original session is gone. X-spin-tail-stability covers a separate feasibility test. No changes to entry files or submissions.

**Progress.** 2026-12-29. Reserved. Launch contingent on the integrated release checks.
