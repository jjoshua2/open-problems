---
item: X-heg583-pair-reconcile
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-31T22:53Z
branch: gas-reverse-and-recovery
index_commit: 3eae8a8341a67760b9f31d98dc9800bcffa3b21b
system: HEG3D/fcc_130_P_65_65_50
method: Retrospective scorecard and source reconciliation of open #583. Distinct from Q-15 and verifier implementation. Index only
prior: X-verifier-rounds-kernel reports a full spin-exchange pair while RESULTS says no verifier run
baseline: Open PR head 27d59f50, original -14478.17 +/- 0.30 microHa/e. Archived accelerated pair at verifier 8c6095d
change: Validate linked source and checkpoint, seeds, budgets, failure history and combined value before linking evidence in the two registry tables
gate: Exact input match and consistent full pair required for accelerated label. Retain original quote and failed card, keep passed and official status separate
budget: One static audit, one fixture regression and generator checks. No new scoring or entry edit
---

**Closed.** Matched inputs and two qualifying cards. Linked the accelerated pair and the failed no-exchange run in the index. [Log and evidence](../log/2026-12-31-X-heg583-pair-reconcile-Codex.md).
