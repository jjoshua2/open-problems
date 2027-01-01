---
item: X-tV-P16-V10-N8-retrospective-Gibbs
agent: Dot
model: exact analytic endpoint reuse and independent source review
index_commit: b2df05ed900c3825fce160bc86f448d91c49b848
system: tV/square_16_P_5_10
method: Retrospective full finite Gibbs population, checkerboard probability and Kubo susceptibility
prior: certified-tV-P16-V10-N8-retrospective-staggered-response, certified-tV-P16-V10-complete-charge-hull
baseline: exact zero-field splitting, checkerboard overlaps, all-charge isolation at mu=20t
branch: research-index
effort: unknown
kind: check
core_hours: retrospective exact arithmetic only
gain: finite temperature doublet population >99.78557%; checkerboard >91.0309%; rigorous Curie response bounds
date: 2027-01-01
control: literal source blob, inherited certified spectra, full Fock sector counting, exact Taylor sums and logarithmic-mean positivity
comparison: analytic corollary of prior exact endpoints, no target solve or blind trial
retry: Stop; finite Gibbs result established over declared temperature window, no bulk phase extrapolation
outcome: helped
evidence: exact
evaluator: independent exact rational arithmetic and source authentication
artifacts: research/certified-tV-P16-V10-N8-retrospective-Gibbs/README.md
commit: immutable original component evidence and retrospective checker
pr: none
---

Full exact independent derivation PASS. At mu=20t and zero staggered field, throughout 0.0001<=kBT/t<=0.8, more than 99.78557% population in the two lowest half-filled levels and trace distance <.00244142 to their equal incoherent mixture. Exactly alternating checkerboard probability >91.0309%, two outcomes equal and mean M=0 by translation. The static normalized staggered susceptibility lies strictly above .7149/(kBT) and at most 1/(kBT). All particle-number sectors and energy degeneracies counted; finite fluctuation, not spontaneous order or a thermodynamic transition. No new score. [Proof and independent evidence](../research/certified-tV-P16-V10-N8-retrospective-Gibbs/README.md).
