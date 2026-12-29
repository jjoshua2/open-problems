---
item: X-spin-634-burn-kernel
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-29T18:13Z
branch: research-spin-guide-kernel-20261229
index_commit: 369e5b918fed46f40d27137d4936aef2fc5824d1
system: J1J2/square_196_P_0.6 (QMBL #634)
method: FP64 determinant proposal throughput during full-length guided burn on square 196
prior: X-spin-634-physical-refresh, X-spin-634-hybrid-mixing, X-sq196-06-634-guided-burn-timing, E-496
baseline: Frozen state at f6b0b5d8, square.dat SHA256 039394b162d6515b12487bc8bcfcd92bc95d54c2b9f26a741a13e30dc61f34a0, stable fff2a682
change: Profile and optimize the verifier guide implementation and scheduling with fixed trajectories. Keep all 4096 corrected sweeps, 16 ordinary sweeps, temperatures and full target checks.
gate: Compare against the pinned engine with fixed starts, seeds and controls. Require identical decisions, endpoints, counters and errors, and at least 5% lower median guide time on held-out work for a speed recommendation. Keep experimental changes separate.
budget: Up to 45 minutes of bounded CPU probes, timing and regression tests. No edits to the pair or scoring state. Stop if equivalence cannot be established.
---

**Overlap check.** X-sq196-06-634-cpu-long-pair and X-sq196-06-634-hybrid-pair own the ordinary and v1 runs. X-spin-tail-stability holds the earlier guide feasibility checks. X-j1j2-sq144-sq256-lef covers training. This assignment uses the frozen signed state, with separate reservations for v2 energy replay, the v2 full pair and guide performance. No submission changes.

**Progress.** 2026-12-29T18:13Z reserved.

2026-12-29. [Completed the fixed-path and four-sweep checks](../log/2026-12-29-X-spin-634-burn-kernel-Codex.md). Guide preview remains outside the 2.9.1 pin.
