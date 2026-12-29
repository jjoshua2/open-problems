---
item: X-spin-634-host-v2
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-29T18:13Z
branch: research-spin-host-dedup-20261229
index_commit: 369e5b918fed46f40d27137d4936aef2fc5824d1
system: J1J2/square_196_P_0.6 (QMBL #634)
method: Identical NetKet local energies using verifier PR 18 and corrected hybrid v2 with C host
prior: X-spin-634-physical-refresh, X-spin-634-hybrid-mixing, X-sq196-06-634-guided-burn-timing, E-496
baseline: Frozen state at f6b0b5d8, square.dat SHA256 039394b162d6515b12487bc8bcfcd92bc95d54c2b9f26a741a13e30dc61f34a0, stable fff2a682
change: Replay v2 samples across all 256 chains plus eight extreme observations, node and regular controls, and run combined sampler tests.
gate: Require exactly equal complex energies, unchanged sampler checks and at least 20% fewer C rows on the warm batches. Report elapsed time and any regressions.
budget: One fixed replay, regression suite, review and fixes before merging. No scoring or resampling.
---

**Overlap check.** X-sq196-06-634-cpu-long-pair and X-sq196-06-634-hybrid-pair own the ordinary and v1 runs. X-spin-tail-stability holds the earlier guide feasibility checks. X-j1j2-sq144-sq256-lef covers training. This assignment uses the frozen signed state, with separate reservations for v2 energy replay, the v2 full pair and guide performance. No submission changes.

**Progress.** 2026-12-29T18:13Z reserved.

2026-12-29. [Completed v2 replay and live energy checks](../log/2026-12-29-X-spin-634-host-v2-Codex.md). No score.
