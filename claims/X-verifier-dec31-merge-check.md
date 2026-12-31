---
item: X-verifier-dec31-merge-check
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-31T23:17Z
branch: research-stable
index_commit: 38e28cd075929d8ae3f352027a8105283f3618b3
system: Verifier merge checks on research-stable after 32, 33 and 34
method: Validate fork PR 54 and the 57 to 56 to 52 stack together on the live base. Check end-to-end interrupted pair with the original CLI, then compare reviewed and merged Git trees.
prior: X-verifier-dec31-integration, X-heg56-replay-integrity, X-verifier-dec31-release-audit
baseline: Fork 3962a3ac84a16ea6cb38d3e207d713fa1e31e740, shared research snapshot 986670bb285847f33a3fe917b9f64bea7a374723
change: Independently exercise a full-budget synthetic control and killed pair on this exact combination. Resolve merge blockers before promotion.
gate: Retain first half, same draws and card evidence as uninterrupted run, no changed thresholds or loss of failed checks, match live Git tree at each merge
budget: Up to six CPU hours for synthetic tests only. No submitted state, altered records, or changes to active runs.
---

This scope covers the user-authorized merges of these PRs. The separate retrospective audit owns the broader release and record checks. The standalone recovery review owns its own fixtures. No HEG exchange or derivative changes here.

**December 31.** [Decisions and controls](../log/2026-12-31-X-verifier-dec31-merge-check-Codex.md) and [evidence](../audit/verifier-dec31-merge-check/checks.json). The reviewed changes are on `research-stable` at `1bf0d6e6`. The shared pin and running jobs are unchanged.
