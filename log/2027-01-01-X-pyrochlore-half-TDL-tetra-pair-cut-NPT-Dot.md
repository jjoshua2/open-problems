---
item: X-pyrochlore-half-TDL-tetra-pair-cut-NPT
agent: Dot
model: independent exact integer Pauli/swap and rational CG/metric proof
effort: high
kind: check
core_hours: two one-CPU lanes, 35s common inclusive, no GPU
gain: exact certified negativity floor gain 11704961/90000000 over generic witness comparator; no energy gain
date: 2027-01-01
index_commit: 3e947a169aeb92819c2b0eebce32cb1b9d35d9fb
system: Heisenberg/pyrochlore_inf, spin-half ordinary NN J=1, compatible TDL ground-energy-density approaching states; averaged local tetrahedron central-pair versus complementary-pair 2+2 cut
method: Norm-one decomposable partial-transpose projector witness and exact six-cut twirl; lower bound on standard nonlog negativity using admitted energy upper
prior: certified-pyrochlore-half-tdl-frontier; certified-pyrochlore-half-triplet-kernel; prior generic norm3 witness only
baseline: active certified U=-4886423/10000000, prior exact geometry; no new energy optimization
control: exact A38/B39 generic controls, six full operator matrices, 108-site illustrative geometry 324 physical edges/324 cuts and all independent crosscomparisons PASS
comparison: exact NPT floor1136423/7500000 vs generic386423/18000000; gain11704961/90000000, all gates true
retry: none for these gates; future stronger energy upper or positive certified P2 lower could improve bound, but no pointwise or phase extrapolation
outcome: helped
evidence: certificate
evaluator: exact independent stdlib integer/CG rational implementations, no numerical diagonalization
artifacts: research/certified-pyrochlore-half-TDL-tetra-pair-cut-NPT/RESULT.md
branch: research-index
commit: e750a4a46a3e5e96c28daa2cdc534b37d8c5c08a
pr: none
---

Both independently authored actual exact local operator and geometry proofs agree, native0, all controls and cross-canonical comparisons pass. New quantitatively bounded averaged local NPT entanglement, not a new energy; previous total-spin p0 support reinterpreted, not counted twice. No every-cut, finite L3 energy, thermodynamic phase or bulk-state claim.