---
item: X-qdot-verifier
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-29T16:18Z
branch: research-qdot-checks and heg-independent-cost
index_commit: d531c1df68a286441030449f7f3775f19ab4cf5a
system: QDot2D harmonic traps, research verifier route for the indexed rows
method: Integrate the quantum dot scorer in verifier PR 1 with research pair validation and total-energy units
prior: X-qdot-certified-lower, E-487 and verifier 088e4d2. Dot's exact lower bounds stay separate
baseline: research-stable ada6888 lacks the QDot2D score path. Compare to solvable two-electron traps and the frozen reference implementation
change: Port scorer, harden shared checks, test valid and invalid states, inventory research-only coverage
gate: Verify indexed instance metadata, independent energies, sampler and gate checks before dispatch. No change to upstream capability labels
budget: CPU only up to three core hours for tests and small controls. Stop before large dot optimization or submission
---

Scorer integration only. No reservation of any solver row. No new certificate. Preserve the separate reference branch.

[Closed with measurements and limitations](../log/2026-12-29-X-qdot-verifier-Codex.md).
