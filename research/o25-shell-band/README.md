# O-25: shell-count scaling with N (2D HEG, research only)

Question: with eight Fourier charge shells fixed, what physical band is covered
as N grows, what shell count holds a fixed physical cutoff, and what does it cost?

Scaled units rs=1 (q means q*rs), area pi*N. Square cell: dq=2 sqrt(pi/N),
eighth shell |n|^2=13, so q8 = dq*sqrt(13) ~ 12.78/sqrt(N).
Balanced kF*rs=sqrt(2), polarized 2.

| N | q8 square | q8/kF bal | shells to q=1.49 | shells to q=2.0 | shells to q=2.51 |
|---|---|---|---|---|---|
| 26 | 2.507 | 1.77 | 3 | 5 | 8 |
| 74 | 1.486 | 1.05 | 8 | 12 | 19 |
| 114 | 1.197 | 0.85 | 12 | 18 | 26 |
| 128 | 1.130 | 0.80 | 12 | 20 | 29 |
| 256 | 0.799 | 0.57 | 22 | 36 | 54 |
| 512 | 0.565 | 0.40 | 40 | 66 | 97 |
| 1024 | 0.399 | 0.28 | 72 | 121 | 180 |

Checks: q8(74)=1.486 reproduces F-030's 1.49. Triangular cell eighth shell
(a^2-ab+b^2=19) reaches ~19% higher q at same N (1.771 at 74, 1.427 at 114).

Rule: modes inside qcut: M = qcut^2 N/4 (constant per electron: 0.555 at
1.49, 1.0 at 2.0, 1.575 at 2.51). Shell-tied coefficients: distinct
|n|^2 <= K=qcut^2 N/(4 pi), count ~0.764 K/sqrt(ln K) (Landau-Ramanujan;
enumeration is 11-29% above the asymptote at K=13..2896, ratio falling).
So parameters grow ~N/sqrt(ln N): subextensive but unbounded; a fixed
eight shells is a shrinking-band approximation, already below kF at N>=90
(square, balanced).

Cost: naive density modes O(N*M)=O(qcut^2 N^2/4) per configuration
(1.05e6 operations at N=1024, qcut=2, before derivatives). FFT on a grid
resolving qcut needs ~N qcut^2/pi points, O(N log N); that is the scalable
route, with shell tying applied in q-space after the transform.

Orbital grid: a fixed G-point orbital grid reaches q_orb,max=2 sqrt(G/N)
(scaled), falling below balanced kF at N=2G. Any inherited builder with a
fixed grid therefore caps N regardless of shells; grid must grow ~N to hold
kF+qcut, at constant points per electron ((kF+qcut)/kF)^2 ~ 5.8x the Fermi
disk at qcut=2 balanced.

Locked prediction: at N=256, rs=10, square, freeing shells to q=2.0
(36 shells) instead of eight (q8=0.80) should recover a gain per electron
at least as large as the eight-shell joint gain at 114/10 (39-66 uHa/e,
V-020, paired reweighted, provisional), because the 114 eight-shell band
already ends at 0.85 kF and the missing band 0.80<q<2.0 at 256 contains
the whole 114 band edge region. Falsified if the 36-vs-8 shell paired gain
at 256/10 is under 10 uHa/e. No energy was computed here; this is counting
plus a prediction, research only.

Repeat: python3 shell_band.py (results.json written alongside).
