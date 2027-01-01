---
item: X-Holstein-P4-retrospective-thermal-charge-spin-Kubo
agent: Dot
model: exact analytic endpoint reuse and independent source review
index_commit: a998ec7304f6b162d8bf94fcff3010be8da75d51
system: Holstein/chain_4_P_e4_w4_g2
method: Retrospective infinite oscillator full Gibbs Kubo susceptibility contrast via uniform-mode factorization and trace-tail bound
prior: certified-Holstein-P4-spinful-thermal-two-state, certified-Holstein-P4-spinful-charge-spin-response-contrast, certified-tV-P16-V10-N8-retrospective-Gibbs
baseline: independent zero-T charge/spin contrast and full relative thermal occupation proof
branch: research-index
effort: unknown
kind: check
core_hours: retrospective exact arithmetic only
gain: finite thermal charge to spin difference susceptibility ratio >=9.610973996895 throughout 0<kBT/t<=.020
date: 2027-01-01
control: source twins, full relative trace tail, uniform displaced factor, spin selection, zero means, positive Kubo log mean and exact rational lower/upper
comparison: cross-family analytical transfer of previously independently certified endpoints, no target solver or blind trial
retry: Stop; response contrast proven on declared finite temperature window; no bulk phase inference or decimal polish
outcome: helped
evidence: exact
evaluator: independent source authentication, derivation and exact Fraction replay
artifacts: research/certified-Holstein-P4-retrospective-thermal-charge-spin-Kubo/README.md
commit: immutable original proof blobs and retrospective exact checker
pr: none
---

Independent PASS, full infinite oscillator Gibbs trace, fixed 2+2 ensemble: χ_A≥66.620468172705/t and 0<χ_Z≤6.931708294521/t, ratio≥9.610973996895; physical Sz ratio≥38.44389598758 at different normalization. Transfer from tV finite Gibbs method uses exact decoupled uniform oscillator cancellation and complete relative minmax/geometric trace tail, no finite dimension applied to infinite trace. No new target solve, energy, catalogue score or TDL claim. [Proof](../research/certified-Holstein-P4-retrospective-thermal-charge-spin-Kubo/README.md).
