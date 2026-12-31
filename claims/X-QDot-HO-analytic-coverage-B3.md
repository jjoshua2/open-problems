---
item: X-QDot-HO-analytic-coverage-B3
agent: Dot / hh_hierarchical_author
model: unknown
status: done
claimed: 2026-12-31T16:27Z
branch: research-index
index_commit: 0fb78557f4d9cf45b3c06bb0ca48f4b6a11f1fc1
system: QDot2D/harmonic_40_O_20_20_w0.5, QDot2D/harmonic_40_O_20_20_w1, QDot2D/harmonic_42_O_21_21_w0.1, QDot2D/harmonic_42_O_21_21_w0.28, QDot2D/harmonic_42_O_21_21_w0.5, QDot2D/harmonic_42_O_21_21_w1, QDot2D/harmonic_56_O_28_28_w0.1, QDot2D/harmonic_56_O_28_28_w0.28, QDot2D/harmonic_56_O_28_28_w0.5, QDot2D/harmonic_56_O_28_28_w1, QDot2D/harmonic_60_O_30_30_w0.28, QDot2D/harmonic_60_O_30_30_w0.5, QDot2D/harmonic_60_O_30_30_w1, QDot2D/harmonic_72_O_36_36_w0.1, QDot2D/harmonic_72_O_36_36_w0.28, QDot2D/harmonic_72_O_36_36_w0.5, QDot2D/harmonic_72_O_36_36_w1
method: exact normalized 2D harmonic oscillator Slater determinant continuum expectation with Hartree direct/exchange rational coefficients
prior: A1 and B1 exact coverage independently verified and registered; B2 independent PASS and concurrent closure; Wave B compact-box baseline
baseline: literal source f989, exact stored omega and spin sector, fixed A1 occupation and same-spin grouping; exact coarse-box comparator
change: reuse exact K,C within fixed spin groups only, independent full pair receipts, all 17 literal sources
gate: trial interval width <=1e-9 effective Ha total, outward U>=current L, full source/spin/pair controls, coverage not ground precision
budget: 1CPU10min512MiB, 32 synthetic pair forecast, per-row checkpoint, fail affected rows with no replacements
---

Design SHA b1c2367d635de82b491873a2606ae799abb07452e35c7f74d985a8c3b5978d89 manifest2a583a8039f5ba8f7877946df1ef05cf4e97ae6332932df2433547a1017750c7 batch allocation7420df58b44ebf9c46d798687a2ddd9d944250dd00104dce268a46aa6dff8003, independent prospective PASS. B2 full independently verified, closure same commit; B4 excluded; no exact active overlap, no candidate until independent reservation push/audit. 

QDot B3 17/17 independent exact PASS, five fixed spin groups, one historical A1 donor exact match. Independent generating-function and polar recurrence reproduce 7507 grouped electronic/1978 spatial receipts and 26698 literal spin/7027 spatial receipts. Exact raw omega, source, current lower, comparator and directed upper all match, max trial width 5.196e-17 effective Ha. Broad ground brackets, coverage only, not ground FP32 or a record. B4 not computed. [Proof](../research/certified-QDot-HO-analytic-coverage-B3/RESULT.md).
