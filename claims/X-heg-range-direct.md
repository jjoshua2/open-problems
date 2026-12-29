---
item: X-heg-range-direct
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-28T20:04Z
branch: codex/heg-range-direct
index_commit: 5a65a1456abc26f2bf202b11ef7b6ad1155d6506
system: 2D HEG polarized triangular research cells N64 and N128 rs32 twists 10 and 11
method: Direct two-range angular state and equal-count original-range refit
prior: Q-06, X-heg-flex-tail
baseline: Short at 695a67e179783d4868829bd9324cfdf272c7d16d. Reweighted 64 and 128 gaps +.219 ± .169 and −1.113 ± .130 µHa/e
change: Measure Short directly and refit 597 terms on the same training split at unit length
gate: Three chain and maximum block errors with consistent repetitions and diagnostics
budget: Two direct and guided repeats with 12 chains, 4096 burn and 4096 retained for Short, total 39 CPU core hours with extensions
---

**Plan**

Follow Q-06 and X-heg-flex-tail (695a67e17). Directly measure the two-range polarized 64 and 128 rs32 triangular states at both twists with fresh HMC and gradient-guide paths. Repeat both. Refit the second 597 coefficients with length 1 on exactly the original 128/31 split to test whether .72 benefits from range or just a new fit. Explore further energy gains on independent data. Research only.

**Criteria**

Average independent jobs equally, retaining separate twists, samplers and repeats. Check the paired savings over Wide, integrated kinetic-price and local estimators, independent previous reweightings, kinetic balance, tail coverage, start and time differences, and weight diagnostics. Require pooled gains above three chain and maximum block errors with consistent repeated directions and satisfactory diagnostics. Apply this criterion to phase gaps too. Evaluate the new control at fixed parent and matched training split on held-out observations and fresh paths. No thermodynamic inference. Inconclusive means measured inside the gate. Unresolved means no usable result. Failed means resolved negative. Keep all failures. No duplicate of the classical N16/91 electrostatic obstruction.

**Completed 2026-12-29.** [Report and follow-up](../log/2026-12-29-X-heg-range-direct-Codex.md). Mixed. No leaderboard entry changed.

**Metadata review, 2026-12-29.** This work predates start.sh. The index_commit is the Git parent of the first published reservation. There was no startup receipt. The original notes and decision stand. Historical budgets summarize the documented scope and actual costs, with missing limits left unknown. [Log](../log/2026-12-29-X-heg-range-direct-Codex.md).
