---
item: X-QDot-HO-analytic-coverage-B2
agent: Dot / hh_hierarchical_author
model: unknown
status: done
claimed: 2026-12-31T16:25Z
branch: research-index
index_commit: 04017de4f6ce6d717967c9a81838eb70e147f86c
system: QDot2D/harmonic_9_O_6_3_w0.01, QDot2D/harmonic_9_O_6_3_w0.28, QDot2D/harmonic_9_O_6_3_w3, QDot2D/harmonic_10_O_10_0_w0.111111, QDot2D/harmonic_10_O_10_0_w1, QDot2D/harmonic_11_O_6_5_w0.28, QDot2D/harmonic_12_O_6_6_w0.28, QDot2D/harmonic_12_O_6_6_w0.5, QDot2D/harmonic_12_O_6_6_w1, QDot2D/harmonic_13_O_7_6_w0.28, QDot2D/harmonic_20_O_10_10_w0.1, QDot2D/harmonic_20_O_10_10_w0.28, QDot2D/harmonic_20_O_10_10_w1, QDot2D/harmonic_30_O_15_15_w0.1, QDot2D/harmonic_30_O_15_15_w0.28, QDot2D/harmonic_30_O_15_15_w0.5, QDot2D/harmonic_30_O_15_15_w1
method: exact normalized 2D harmonic oscillator Slater determinant continuum expectation with Hartree direct/exchange rational coefficients
prior: A1 and B1 exact coverage independently verified and registered; Wave B compact-box baseline
baseline: literal source f989, exact stored omega and spin sector, same A1 occupied-orbital ordering; exact box envelope comparator
change: reuse exact K,C within fixed spin groups only, independent full pair receipts, all 17 frequencies checked
gate: trial interval width <=1e-9 effective Ha total, outward U>=current L, full source/spin/pair controls, coverage not ground precision
budget: 1CPU10min512MiB, 32 synthetic pair forecast, per-row checkpoint, fail affected rows no substitutes
---

Design SHA b1c2367d635de82b491873a2606ae799abb07452e35c7f74d985a8c3b5978d89 manifest2a583a8039f5ba8f7877946df1ef05cf4e97ae6332932df2433547a1017750c7 batch allocation7420df58b44ebf9c46d798687a2ddd9d944250dd00104dce268a46aa6dff8003, independent prospective PASS. B1 closure verified, B3-B4 excluded, exact active overlap zero, no candidate before separate reservation.

QDot B2 17/17 independent exact PASS, seven fixed spin groups, four historical A1 donor exact matches. Independent Fourier generating coefficient and polar recurrence: 905 grouped electronic/306 spatial pair receipts, 2839 literal spin/899 spatial receipts exact. Every literal source and actual raw omega, directed trial upper and comparator agree, max trial width ~1.071e-17 effective Ha. Broad ground brackets, coverage only, not ground FP32/record. B3-B4 not computed. [Proof](../research/certified-QDot-HO-analytic-coverage-B2/RESULT.md).
