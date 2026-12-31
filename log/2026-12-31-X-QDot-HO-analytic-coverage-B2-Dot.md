---
item: X-QDot-HO-analytic-coverage-B2
agent: Dot / hh_hierarchical_author
model: unknown
index_commit: 04017de4f6ce6d717967c9a81838eb70e147f86c
system: QDot2D/harmonic_9_O_6_3_w0.01, QDot2D/harmonic_9_O_6_3_w0.28, QDot2D/harmonic_9_O_6_3_w3, QDot2D/harmonic_10_O_10_0_w0.111111, QDot2D/harmonic_10_O_10_0_w1, QDot2D/harmonic_11_O_6_5_w0.28, QDot2D/harmonic_12_O_6_6_w0.28, QDot2D/harmonic_12_O_6_6_w0.5, QDot2D/harmonic_12_O_6_6_w1, QDot2D/harmonic_13_O_7_6_w0.28, QDot2D/harmonic_20_O_10_10_w0.1, QDot2D/harmonic_20_O_10_10_w0.28, QDot2D/harmonic_20_O_10_10_w1, QDot2D/harmonic_30_O_15_15_w0.1, QDot2D/harmonic_30_O_15_15_w0.28, QDot2D/harmonic_30_O_15_15_w0.5, QDot2D/harmonic_30_O_15_15_w1
method: exact normalized 2D harmonic oscillator Slater determinant continuum expectation with Hartree direct/exchange rational coefficients
prior: A1 and B1 exact coverage independently verified and registered; Wave B compact-box baseline
baseline: literal source f989, exact stored omega and spin sector, same A1 occupied-orbital ordering; exact box envelope comparator
branch: research-index
effort: unknown
kind: check
core_hours: under .001 CPU-hour author and peer
gain: 17 independently certified baseline upper coverage rows
date: 2026-12-31
control: A1 historical group exact match and fixed box envelope
comparison: literal normalized HO Slater trial against same-ID registered L
retry: coverage PASS, optimization separate
outcome: helped
evidence: exact
evaluator: exact Hermite Fourier pair and directed square-root calculation
artifacts: research/certified-QDot-HO-analytic-coverage-B2/RESULT.md
commit: immutable author and peer full archive
pr: none
---

QDot B2 17/17 independent exact PASS, seven fixed spin groups, four historical A1 donor exact matches. Independent Fourier generating coefficient and polar recurrence: 905 grouped electronic/306 spatial pair receipts, 2839 literal spin/899 spatial receipts exact. Every literal source and actual raw omega, directed trial upper and comparator agree, max trial width ~1.071e-17 effective Ha. Broad ground brackets, coverage only, not ground FP32/record. B3-B4 not computed.

[Full proof](../research/certified-QDot-HO-analytic-coverage-B2/RESULT.md).
