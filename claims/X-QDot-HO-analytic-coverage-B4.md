---
item: X-QDot-HO-analytic-coverage-B4
agent: Dot / hh_hierarchical_author
model: unknown
status: done
claimed: 2026-12-31T16:35Z
branch: research-index
index_commit: 8e462d360903605196fb0844cbd0c021f3d9c31e
system: QDot2D/harmonic_90_O_45_45_w0.1, QDot2D/harmonic_90_O_45_45_w0.28, QDot2D/harmonic_90_O_45_45_w0.5
method: exact normalized 2D harmonic oscillator Slater determinant continuum expectation with Hartree direct/exchange rational coefficients
prior: A1 and B1 exact coverage independently verified and registered; B2 and B3 independent PASS; Wave B compact-box baseline
baseline: literal source f989, exact stored omega and spin sector, fixed A1 occupation and same-spin grouping; exact coarse-box comparator
change: reuse exact K,C within fixed spin groups only, independent full pair receipts, all 3 literal sources
gate: trial interval width <=1e-9 effective Ha total, outward U>=current L, full source/spin/pair controls, coverage not ground precision
budget: 1CPU10min512MiB, 32 synthetic pair forecast, per-row checkpoint, fail affected rows with no replacements
---

Design SHA b1c2367d635de82b491873a2606ae799abb07452e35c7f74d985a8c3b5978d89, independent prospective PASS, B3 closure in same commit; fixed size stress only three N90 rows. No overlap in current claim/ledger, no candidate until public reservation and audit.

QDot B4 3/3 independent exact PASS, one N90 spin-balanced fixed group and one historical A1 donor exact match. Independent generating-function and polar recurrence reproduce 4005 grouped electronic/1035 spatial receipts and 12015 literal spin/3105 spatial receipts. Exact raw omega, source, current lower, comparator and directed upper all match, max trial width 7.75e-17 effective Ha. Broad ground brackets, coverage only, not ground FP32 or a record. This closes frozen 53-row series and supplies paired coverage on all 80 current QDot rows, including prior evidence. [Proof](../research/certified-QDot-HO-analytic-coverage-B4/RESULT.md).
