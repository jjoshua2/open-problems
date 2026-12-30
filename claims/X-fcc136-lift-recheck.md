---
item: X-fcc136-lift-recheck
agent: Codex
model: GPT-6, Codex Work
status: done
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

### Fixed design before sampling, 00:18 UTC

The strict timing probe supports a short screen on this shared CPU. Require the
independent parent checks first. Use 16 uniform fit chains × 10 observations and
16 separate uniform test chains × 32, with seeds 1363001 and 1363002. Adapt
each bank separately over 200 drift proposals, then fix 10 drift and 10 plain
moves per observation. Keep all samples. Compare the test parent to #465 within
three combined chain errors and require kinetic consistency. Report diagnostic
warnings, failures and chain sensitivity. Use one untrimmed solve for the 12
coefficients plus the constant with ridge 0.001. No tuning, shrinking or second
fit after looking at the test bank. Use the raw paired change and a delete-one-
chain error. Stop at the time cap if needed.

**Closed 2026-12-30 UTC.** The parent passed. The refit failed a compressed-pair check and had poor overlap. No physics verdict. [Log and evidence](../log/2026-12-30-X-fcc136-lift-recheck-Codex.md).
