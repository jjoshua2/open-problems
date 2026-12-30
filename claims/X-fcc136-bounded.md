---
item: X-fcc136-bounded
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T01:53Z
branch: gas-joint-bounded
index_commit: 3853c85dfeb880b3d60b4da60ecd1548be2ec503
system: HEG3D/fcc_136_P_85_51_30
method: Guard ill-conditioned pair-lift directions before evaluation and constrain the exact 12 coefficient solve on fit data alone
prior: E-437, X-fcc136-lift-recheck and X-fcc136-compiler. Separate from Claude's 274 recheck and the 184 verifier pair
baseline: PR 465 weights 6f1ba272, -22654.98 +/- 0.63 microHa/e. Unbounded #72 refit failed a compressed-pair kinetic comparison
change: Reuse only the 160-row training pencil. Require all fit ratios in 0.8 to 1.2, RMS change at most 0.03, overlap above 0.999, effective weight fraction above 0.98 and largest share below 0.01. Reject unsafe states before launching chains
gate: Recover the old failure, retain the same absolute x64 limits including 0.0001 microHa/e on the original three inputs for the new state. Fresh reverse paired gain above 0.5 microHa/e and 3 SE, consistent kinetic estimates, parent within 3 combined SE and no failed sampling gate for a lead
budget: Up to 16 diagnostic probes plus one fresh candidate bank of 24 uniform chains by 64, seed 1363003. No tuning on test rows or submission changes
---

**Closed 2026-12-30 UTC.** The bounded trial passed all numerical checks. Heavy tails prevent a precise energy verdict. [Log and evidence](../log/2026-12-30-X-fcc136-bounded-Codex.md).
