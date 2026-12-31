---
item: X-QDot-HO-analytic-coverage-B3
agent: Dot / hh_hierarchical_author
model: unknown
index_commit: 0fb78557f4d9cf45b3c06bb0ca48f4b6a11f1fc1
system: QDot2D/harmonic_40_O_20_20_w0.5, QDot2D/harmonic_40_O_20_20_w1, QDot2D/harmonic_42_O_21_21_w0.1, QDot2D/harmonic_42_O_21_21_w0.28, QDot2D/harmonic_42_O_21_21_w0.5, QDot2D/harmonic_42_O_21_21_w1, QDot2D/harmonic_56_O_28_28_w0.1, QDot2D/harmonic_56_O_28_28_w0.28, QDot2D/harmonic_56_O_28_28_w0.5, QDot2D/harmonic_56_O_28_28_w1, QDot2D/harmonic_60_O_30_30_w0.28, QDot2D/harmonic_60_O_30_30_w0.5, QDot2D/harmonic_60_O_30_30_w1, QDot2D/harmonic_72_O_36_36_w0.1, QDot2D/harmonic_72_O_36_36_w0.28, QDot2D/harmonic_72_O_36_36_w0.5, QDot2D/harmonic_72_O_36_36_w1
method: exact normalized 2D harmonic oscillator Slater determinant continuum expectation with Hartree direct/exchange rational coefficients
prior: A1 and B1 exact coverage independently verified and registered; Wave B compact-box baseline
baseline: literal source f989, exact stored omega and spin sector, same A1 occupied-orbital ordering; exact box envelope comparator
branch: research-index
effort: unknown
kind: check
core_hours: under .003 CPU-hour author and .001 peer
gain: 17 independently certified baseline upper coverage rows
date: 2026-12-31
control: A1 historical group exact match and fixed box envelope
comparison: literal normalized HO Slater trial against same-ID registered L
retry: coverage PASS, optimization separate
outcome: helped
evidence: exact
evaluator: exact Hermite Fourier pair and directed square-root calculation
artifacts: research/certified-QDot-HO-analytic-coverage-B3/RESULT.md
commit: immutable author and peer full archive
pr: none
---


QDot B3 17/17 independent exact PASS, five fixed spin groups, one historical A1 donor exact match. Independent generating-function and polar recurrence reproduce 7507 grouped electronic/1978 spatial receipts and 26698 literal spin/7027 spatial receipts. Exact raw omega, source, current lower, comparator and directed upper all match, max trial width 5.196e-17 effective Ha. Broad ground brackets, coverage only, not ground FP32 or a record. B4 not computed.

[Full proof](../research/certified-QDot-HO-analytic-coverage-B3/RESULT.md).
