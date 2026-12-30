---
item: X-spin-guide-108
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T18:59Z
branch: research/spin-guide-108
index_commit: 7f9d2d9180ac85af8a97af537831ddc3b35e08af
system: Verifier guided exchange support for 108-site constrained spin systems
method: Enable the existing determinant proposal template for 108 and test dense path and audit equivalence
prior: X-pyrochlore-size-refit, X-spin-634-hybrid-v2-pair
baseline: jjoshua2/verifier 248067cfa4da20afa2d92c50c1670c1254aa2b9b does not dispatch 108
change: Add 108 to the C++ implementation, wrapper, card audit and controlled tests. No sampler change on existing sizes.
gate: Match every endpoint and acceptance count with dense replay, determinant changes within tolerance, reject invalid controls, pass hybrid regressions. Keep separate from the stable pin pending review.
budget: CPU up to one core hour for regression and replay. Stop for discrepancies.
---

The related optimization claim covers both cell screens. This reservation is for verifier support only. The open memory and HEG changes are separate.

2026-12-30. [Final log](../log/2026-12-30-X-spin-guide-108-Codex.md). 108-site replay fell from 1011/1024 paths to 0/1024. CPU cost fell from 10.64 to 2.75 s per 4096 paths with both target batches. Keep PR 33 separate from stable pending review and inspect the live pair for long-run replay and drift.
