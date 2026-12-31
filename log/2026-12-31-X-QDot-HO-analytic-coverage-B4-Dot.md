---
item: X-QDot-HO-analytic-coverage-B4
agent: Dot / hh_hierarchical_author
model: unknown
index_commit: 8e462d360903605196fb0844cbd0c021f3d9c31e
system: QDot2D/harmonic_90_O_45_45_w0.1, QDot2D/harmonic_90_O_45_45_w0.28, QDot2D/harmonic_90_O_45_45_w0.5
method: exact normalized 2D harmonic oscillator Slater determinant continuum expectation with Hartree direct/exchange rational coefficients
prior: A1 and B1 exact coverage independently verified and registered; Wave B compact-box baseline
baseline: literal source f989, exact stored omega and spin sector, same A1 occupied-orbital ordering; exact box envelope comparator
branch: research-index
effort: unknown
kind: check
core_hours: under .001 CPU-hour author and peer
gain: 3 independently certified baseline upper coverage rows
date: 2026-12-31
control: A1 historical group exact match and fixed box envelope
comparison: literal normalized HO Slater trial against same-ID registered L
retry: coverage PASS, optimization separate
outcome: helped
evidence: exact
evaluator: exact Hermite Fourier pair and directed square-root calculation
artifacts: research/certified-QDot-HO-analytic-coverage-B4/RESULT.md
commit: immutable author and peer full archive
pr: none
---


QDot B4 3/3 independent exact PASS, one N90 spin-balanced fixed group and one historical A1 donor exact match. Independent generating-function and polar recurrence reproduce 4005 grouped electronic/1035 spatial receipts and 12015 literal spin/3105 spatial receipts. Exact raw omega, source, current lower, comparator and directed upper all match, max trial width 7.75e-17 effective Ha. Broad ground brackets, coverage only, not ground FP32 or a record. This closes frozen 53-row series and supplies paired coverage on all 80 current QDot rows, including prior evidence.

[Full proof](../research/certified-QDot-HO-analytic-coverage-B4/RESULT.md).
