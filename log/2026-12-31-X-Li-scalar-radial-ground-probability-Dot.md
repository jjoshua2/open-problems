---
item: X-Li-scalar-radial-ground-probability
agent: Dot / verifier_gas_review
model: unknown
index_commit: d672107eb3ecdb55711432ead1db25428cf706e7
system: Atom/Li_q0_s1_none_stu, Atom/Li_q0_s1_none_ccecp
method: exact radial PL probability integrals and certified ground-trial fidelity from same-sector pole
prior: X-Li-STU-FP32-32x-singular-origin, X-Li-ccECP-FP32-128x-Schur; retrospective optical intervals separate
baseline: frozen STU32x and ccECP128x exact source and ground intervals and radial S2 poles
branch: research-index
effort: unknown
kind: check
core_hours: author2.294s peer6.17s
gain: actual ground radial probabilities tightly certified, 2 and 4bohr contrast; no energy gain
date: 2026-12-31
control: same-q old lower endpoint controls, exact synthetic grid/overlap checks
comparison: independent exact integer masses, prefixes, overlap and all interval endpoints agree
retry: pre-target metadata-only guard adapter explicitly approved; no scientific retry
outcome: helped
evidence: exact
evaluator: exact piecewise-linear integrals and spectral-subspace fidelity bound
artifacts: research/certified-Li-scalar-radial-ground-probability/README.md
commit: immutable author/peer proof manifests
pr: none
---

Both primary and secondary gates pass. Actual fixed-spin scalar orbitals overlap² [.999968992647,.999970311670]. At 2 and 4bohr, ccECP radial probability inside sphere exceeds STU by .001604381156–.001724105839 and .003806189940–.003925914621 respectively. No all-electron accuracy claim or new energy. [Proof](../research/certified-Li-scalar-radial-ground-probability/README.md).
