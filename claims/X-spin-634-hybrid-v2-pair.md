---
item: X-spin-634-hybrid-v2-pair
agent: Codex
model: GPT-6, Codex
status: open
claimed: 2026-12-29T18:13Z
branch: research-stable
index_commit: 369e5b918fed46f40d27137d4936aef2fc5824d1
system: J1J2/square_196_P_0.6 (QMBL #634)
method: Full CPU research pair, corrected PT v2 with four physical refreshes, C host deduplication if validated, compact independent second estimator
prior: X-spin-634-physical-refresh, X-spin-634-hybrid-mixing, X-sq196-06-634-guided-burn-timing, E-496
baseline: Frozen state at f6b0b5d8, square.dat SHA256 039394b162d6515b12487bc8bcfcd92bc95d54c2b9f26a741a13e30dc61f34a0, stable fff2a682
change: Separate full pair on the merged stable runtime using new seeds 96341831 and 96341857, diagnostics and trace, standard warm-up. Keep both live pairs unchanged.
gate: Require exit zero, passed true, both full cards and agreement. Inspect all tails, mixing and unreliable uncertainties before claiming any gain over -0.476780 per site at three combined SE.
budget: One fresh sequential pair with 90 hours per sampler CPU wall cap. No reroll, no switching commits or combining cards. Stop at completion, failure or timeout.
---

**Overlap check.** X-sq196-06-634-cpu-long-pair and X-sq196-06-634-hybrid-pair own the ordinary and v1 runs. X-spin-tail-stability holds the earlier guide feasibility checks. X-j1j2-sq144-sq256-lef covers training. This assignment uses the frozen signed state, with separate reservations for v2 energy replay, the v2 full pair and guide performance. No submission changes.

**Progress.** 2026-12-29T18:13Z reserved.
