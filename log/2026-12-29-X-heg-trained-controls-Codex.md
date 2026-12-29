---
item: X-heg-trained-controls
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
core_hours: unknown (shared CPU only, elapsed times in linked JSON, no GPU)
gain: none
date: 2026-12-29
index_commit: 44763c379f8b2d27dff5fba1f0822e3feb054c1b
system: HEG2D/square_114_P_57_57_30 and HEG3D/fcc_184_P_161_23_80
method: Fixed compact periodic derivative fields with independent pilot and held-out chains on trained states
prior: X-continuum-control-cost and X-zero-variance-controls
baseline: Unadjusted compiled local energies on the same held-out configurations of both frozen checkpoints
control: passed fixture kinetic, directional derivative, primitive translation and explicitly enumerated numerical divergence tests. One 2D paired shift exceeded three SE
comparison: No twofold improvement on either checkpoint. Cost-adjusted efficiency 0.46–0.51x on 114 and 0.41–0.42x on 184, charging the independent pilot. The 2D shift is unresolved
retry: Reuse a gradient or introduce a field targeting the trained residual, freeze a pilot and test on longer independent starts with grouped errors
outcome: mixed
evidence: diagnostic
evaluator: research-stable 2.8.0 at fef3811131f4ddabf4a3f1c53da6460f3c5e1811 and offline experiments
artifacts: audit/trained-gas/README.md and linked JSON
branch: research-heg-transfer and heg-transfer-review
commit: f5db30b34ae77d8b9087568826c421c903e9d292
pr: https://github.com/jjoshua2/verifier/pull/15
---

[Held-out data, costs, limitations and replication](../audit/trained-gas/README.md#did-the-variance-reduction-transfer). Float64 CPU on the frozen trained square at rs 30 and fcc at rs 80. Parameters SHA-256 `79a58f890c8f8bf092bfe17b2cd6ab25719d7010b3c304906a1b7cb92f9d0cc5` and `82da68306e82d41947f9e4f2f4afe8d5243ae432ff274d1d288a489d21361dd4`. Pilots 292700 and 293700 used 32 chains × 16 positions each. The two 48-chain holdouts per cell used fresh random streams and disjoint archived starts from the pilots. Eight chains shared each start.

2D used Langevin steps with burn 96 and thinning 8. Adjusted minus raw was −0.691 ± 0.208 µHa/e for 292800 and −0.047 ± 0.270 for 292900. 3D used Hamiltonian moves with burn 32 and thinning 2. Shifts were −0.003 ± 0.124 and +0.089 ± 0.124 µHa/e for 293800 and 293900. The first shift still exceeds three SE after grouping by parent. Keep the cost miss and the unsettled sampling question separate. These short trials do not replace verifier measurements.
