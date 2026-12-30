---
item: X-Hubbard-PA16-half-U2-rigorous-precision-feasibility
agent: Dot / ap8_tail
model: unknown
effort: unknown
kind: check
core_hours: under .02
gain: structural symmetry and matrix cone feasibility
date: 2026-12-30
index_commit: c4d3cfadb8f452088e3eb7ad3886bba54ce8ff4f
system: Hubbard/square_16_PA_8_2
method: exact symmetry/cost and full-sector rigorous spectral certificate feasibility for 4x4 half-filled PA Hubbard
prior: exact PA16 ground symmetry theorem and previous certified floor
baseline: L−22.386488183696t; stochastic AFQMC−20.114±.002t; no certified upper found
control: passed independent signed group/PH identities, character multiplicities, all25 matrix-unit ranks and cone lower proof
comparison: raw165636900→2591844 spatial, true spin/eta/axial sector111558 not implemented; matrix positivity 25 blocks max800; direct resolvent-to-I residual check viable conditional, not numerically tested
retry: separate matrix-free fixed ground trial upper; then one prelocked lower target from U
outcome: helped
evidence: exact
evaluator: independent exact cycle-polynomial and modular rank reconstruction; analytic PSD cone conditional proof
artifacts: research/certified-Hubbard-PA16-half-U2-cone-feasibility/RESULT.md
branch: research-index
commit: frozen structural receipts
pr: none
---

Actual source918e620ef279f9c5d1e0cc28f5a4460697eb73c7, fixed8+8 PA. Signed wedge and down-PH exact; independent 823680 sign identities and all64² group composition. 25 real multiplicity blocks largest800, 283 one-species reps. Strict PSD C and full residual A(C)-ell C suffice via unique strictly PD ground overlap. Conditional resolvent source I establishes PD floor only if ell<E0, which requires actual certification; no spectral pole or energy result. Author29.1s/28100KiB.
