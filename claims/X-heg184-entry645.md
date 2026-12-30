---
item: X-heg184-entry645
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T19:40Z
branch: gas-184-reconcile
index_commit: 229844a27854f6f5dcce1eed3f34edd45cba1b97
system: HEG3D/fcc_184_P_161_23_80
method: Reconcile #645 with the frozen benchmark and the later pair. Split closing from sampling costs in the timing comparison
prior: X-heg-fast-kernel-option, X-heg184-closing-memory. The index labels this cell started despite #645
baseline: PR 645 at 9e5325cb versus state and checkpoint at 37437346, accelerated comparison in Claude's log on 000addfe
change: Check entry metadata, packaged source, reported hashes and recorded sample counts, separate warnings, records and elapsed costs. Refresh one entry and the progress figures
gate: Require same instance, checkpoint SHA-256 and model file, two 65536-row runs for the entry and separate warning and gate information. No attribution of a later run to the earlier PR
budget: Read-only comparison of one public entry, two sets of results, and generated index views. No new sampling, pin or live entry edits
---

**Closed 2026-12-30 UTC.** Reconciled the existing accelerated entry. The original 32-sample closing check and the later pair are separate. [Log and evidence](../log/2026-12-30-X-heg184-entry645-Codex.md).
