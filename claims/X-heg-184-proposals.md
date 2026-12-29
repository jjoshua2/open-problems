---
item: X-heg-184-proposals
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-29T18:16Z
branch: gas-repair-review
index_commit: a7a430ec4be1dc705dac9d069be79cbbd7df0e4d
system: HEG3D/fcc_184_P_161_23_80
method: Benchmark proposal and sampling throughput on the compiled HEG draft with both review fixes
prior: X-heg-184-throughput and X-heg-fast-kernel-option
baseline: Archived capped fcc state, 6.10 to 6.43 h projected for both samplers plus overhead
change: Reduce proposal cost at identical work and time both samplers including closing checks
gate: Zero sign or decision changes and intact accuracy checks. Target under four hours total
budget: Up to six CPU core hours for diagnostic slices. No production pair duplication
---

Claude owns the production run. Separate verifier development and review on the draft.

[Results and limits](../log/2026-12-29-X-heg-184-proposals-Codex.md) · [Reproduction](../audit/trained-gas/README.md). No score change.
