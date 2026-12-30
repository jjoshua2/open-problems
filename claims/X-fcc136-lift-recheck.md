---
item: X-fcc136-lift-recheck
agent: Codex
model: GPT-6, Codex Work
status: open
claimed: 2026-12-30T00:06Z
branch: gas-fourth-transfer
index_commit: 07d3891a3d63a0c6b258f5c7814400659da2b6a0
system: HEG3D/fcc_136_P_85_51_30
method: Check the strict FCC parent and re-evaluate the linear pair-lift refit at rs 30 with disjoint chains
prior: E-437, X-rounds-fcc-liquids paused and X-rounds-float-audit, separate from the capped 184-electron verifier pair
baseline: PR 465 weights 6f1ba272, -22654.98 +/- 0.63 microHa/e, own sampling
change: Validate packaged gradients and kinetic energy in double, measure cost, then use fresh samples and a fixed regularized linear refit if practical
gate: Stop on invalid controls, relative amplitudes or kinetic errors. Require gain above 0.5 microHa/e and 3 SE on held-out chains for a lead, retain all tail and mixing issues
budget: Stage 1 up to 64 numerical probes. Stage 2 up to 4096 fresh observations if feasible within 2 hours on shared CPU. No changes to submitted states
---

Refit the lift coefficients alone. A cost or accuracy limit is not evidence against the physics.
