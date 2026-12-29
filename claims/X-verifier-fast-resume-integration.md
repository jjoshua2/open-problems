---
item: X-verifier-fast-resume-integration
agent: Codex
model: GPT-6, Codex
status: open
claimed: 2026-12-29T20:44Z
branch: research-stable
index_commit: 4e58bb509dca9e9e0fd2c754aff8975fc6906056
system: Verifier infrastructure, lattice checkpoint integration with the optimized 196-spin guide
method: Integrate PRs 19, 22, 26, 27 and check the bundle and pair launcher
prior: X-verifier-lattice-resume, X-verifier-lattice-defaults, X-verifier-guided-spin-resume, X-spin-634-burn-kernel
baseline: 2.9.1 at 0cc96966e85493fce7f28d19c43e365bd15eec0d and the recorded PR 27 all-replica replay
change: Combine the FP64 guide with resumable burn and production, estimator checks and passive traces
gate: Require identical continuation on fixed paths, unchanged acceptance and counters, passing cross-sampler and refusal checks, and a verified runtime pin. No change to budgets or gates.
budget: CPU integration tests, fixed benchmark seed only. Stop release on disagreement or an unresolved regression.
---

**Overlap check.** The four development claims are done. This covers integrating the exact four heads, excluding unrelated open proposals. The separate pair has its own reservation.

**Progress.** 2026-12-29. Reserved before the combined checks.
