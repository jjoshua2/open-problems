---
item: X-soc19-submission
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-29T14:55Z
branch: entry-soc19-grouped-20261229
index_commit: c20cfb40b939d4a4eda4b345a19736387514cb50
system: Impurity/TB-DMFT-SOC_19
method: Repackage the winning grouped arms MPS for publication and repeat the research pair on the final bytes
prior: Q-07, X-impurity-variance-step, X-impurity-optimizer
baseline: χ960 full complex128 total -219.76691104318792, SHA-256 1fa6cd79f870eda19f66af4c3535f619f52b7b397dfb20dd7f7c2602ab8481f5
change: Test a compact HDF5 representation, verify the published precision and check entry feasibility.
gate: Require energy at least 1e-10 below -219.76691098485568 with a passing research pair on identical bytes. Disclose the upstream measurement dependency.
budget: CPU only, HDF5 roundtrip, separate cross-check and frozen pair. No changes to existing submissions.
---

Separate from the three pending smaller entries and verifier implementation work.

2026-12-29. [Final log](../log/2026-12-29-X-soc19-submission-Codex.md). Submitted the original complex128 file in [#641](https://github.com/quantum-many-body-leaderboard/open-problems/pull/641). Awaiting the organizer. Leave the entry branch unchanged.
