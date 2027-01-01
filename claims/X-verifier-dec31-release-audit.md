---
item: X-verifier-dec31-release-audit
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-31T23:12Z
branch: research-verify-dec31-controls
index_commit: 952ea16b27883140f5c5552761a997dc6896789b
system: Verifier release and retrospective checks on frozen entries in the December 31 research index
method: Reproduce mixed-spin translation, Gaussian basis and kernel, MPS gauge, pairing, diagnostics and joint restart risks, then screen archived entries against affected routes
prior: X-verifier-dec31-integration, X-heg56-replay-integrity, X-verifier-review-dec31pm-muse and VERIFIER_AUDIT
baseline: research pin 986670bb285847f33a3fe917b9f64bea7a374723 and fork 21538b3b448bdaaf88dddfa016e598acd9b37823
change: Integrate checked fork patches, test failures and positive controls, audit frozen evidence by PR and digest, replay accessible states on changed checks
gate: Reproduce each failure, preserve positive controls and independent checks. Require fresh matched full pairs to change sampling status. Report unavailable artifacts and uncertainty separately.
budget: Up to eight CPU hours on tests and retrospective diagnostic replays. Stop a replay on an input mismatch or a failed gate. No solver changes, submissions or modifications to live runs.
---

The scope covers verifier engineering and retrospective validation only. X-heg56-replay-integrity owns its standalone #57 regression. This check covers integration with the compiled evidence and exchange branches. X-heg583-pair-reconcile owns the registry label for #583. Other reservations retain their experiments. The audit does not retry active work or amend historical cards.


The release and historical diagnostic audit are complete. The separately requested fixed-seed verification runs continue under the [published ledger](../audit/verifier-dec31-release/README.md). Preserve these run IDs to avoid duplicate work.
