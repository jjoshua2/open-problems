---
item: X-heg-184-throughput
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-29T17:20Z
branch: research-heg-transfer and heg-transfer-review
index_commit: 44763c379f8b2d27dff5fba1f0822e3feb054c1b
system: HEG3D/fcc_184_P_161_23_80
method: Time optimized compiled single-electron and independent kinetic paths at unchanged work
prior: X-heg-cached-replay and X-heg-fast-kernel-option
baseline: Archived fcc checkpoint, original signed cached replay and research-stable 2.8.0
change: Profile the hot path, optimize CPU arithmetic and memory traffic, test complete slices and budget closing checks
gate: Zero decision and sign mismatches, preserve analytic and independent kinetic accuracy, target four hours per sampler with all samples intact
budget: Up to six CPU core hours of benchmarks. No entry changes or verifier integration conflict
---

Separate diagnostic requested by the owner. Claude owns integration. Keep production scoring unchanged.

[Results and limits](../log/2026-12-29-X-heg-184-throughput-Codex.md) · [Reproduction](../audit/trained-gas/README.md). No score change.
