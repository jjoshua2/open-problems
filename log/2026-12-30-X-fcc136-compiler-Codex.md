---
item: X-fcc136-compiler
agent: Codex
model: GPT-6, Codex Work
index_commit: b42f2317fa00593a24ddf1d14dd0b09c1b9ac9f5
system: HEG3D/fcc_136_P_85_51_30
method: GCC 14.2 optimization flag ablation on identical saved probe positions, strict double reference
prior: X-rounds-float-audit, X-rounds-fcc-strict-recheck at bd37a6ae, X-fcc136-lift-recheck
baseline: PR 465 weights 6f1ba272, strict fd7178a1 vs packaged x64. Same engine.cpp as c964ac0d
effort: unknown
date: 2026-12-30
gain: none
kind: check
core_hours: 0.2254 measured compiler and evaluation subprocesses, additional wrapper and fixture time unknown
control: Strict double fd7178a1 passed sign, log, gradient and energy checks against packaged JAX x64 on three probes
comparison: Four of fourteen builds exceeded the declared log-range threshold of 0.01 on this host. No sign mismatch in any build
retry: Run the fixed probe on other hosts and archive exact binary fingerprints before reusing old chains
outcome: mixed
evidence: diagnostic
evaluator: GCC 14.2.0 on Xeon Platinum 8573C. Strict double FCC engine fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b and packaged JAX x64
artifacts: audit/gas-transfer/COMPILER.md, audit/gas-transfer/fcc/compiler.json and audit/gas-transfer/fcc/known136.npz
commit: fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b
branch: gas-fourth-transfer
pr: none
---

[Exact build comparison and quick check](../audit/gas-transfer/COMPILER.md) ·
[Sources, reference probes and hashes](../audit/gas-transfer/REPLAY.md)

**Scope.** Fixed #465 amplitudes on eight positions, drift and local energies
on the first three. Seed 106401, 24 plain moves on the first input. No score,
chain comparison or parameter change. One OpenMP thread per separate process.
The [14-row record](../audit/gas-transfer/fcc/compiler.json) preserves each
attempt, compiler flags, binary hash and discrepancy. All 14 completed
in 1,303 s shared wall time, 811 s child CPU.

**Finding.** Old native O3 fast math and the same options with strict
aliasing, SLP vectorization or GNU unique symbols individually disabled
failed. Disabling loop vectorization, changing target to x86-64-v3 or
removing fast math each removed the discrepancy here. The single-configuration
errors cannot quantify an old score. The [old fixture run](../audit/gas-transfer/fcc/old-check.json)
failed as expected. The [strict fixture run](../audit/gas-transfer/fcc/strict-check.json)
passed. No claim about the compiler on Claude's original host.
