---
title: Shell count to hold a fixed physical wavenumber band as N grows (2D)
origin: ours
source:
models: HEG2D
status: derived
checked_how: enumerated square and triangular shells in own script, Muse, 2026-12-23; q8(74)=1.486 reproduces F-030's 1.49
code:
experiments: O-25, F-030, F-075, V-020, E-027
carries_to: HEG3D, Hubbard
carry_tried: no
added: 2026-12-23, Muse
---

$$
q_8 = 2\sqrt{\pi/N}\,\sqrt{13}\approx 12.78/\sqrt{N},\qquad
M(q_{\rm cut}) = q_{\rm cut}^2 N/4,\qquad
n_{\rm shells}(K)\sim 0.764\,K/\sqrt{\ln K},\ K=q_{\rm cut}^2N/(4\pi)
$$

**Symbols:** N electrons; q in scaled units q*rs; q8 band edge of eight square-cell Fourier shells (eighth |n|^2=13); M reciprocal modes inside qcut; K=(qcut/dq)^2 with dq=2 sqrt(pi/N); balanced kF*rs=sqrt(2), polarized 2.

**Holds when:** 2D periodic cell at fixed density, shells = distinct |n|^2 (square) — triangular eighth shell is 19 and reaches ~19% higher q. Enumeration sits 11-29% above the Landau-Ramanujan asymptote at K=13..2896. Eight fixed shells fall below balanced kF at N>=90 (square); holding qcut=2 needs 18 shells at N=114, 36 at 256, 121 at 1024. Naive mode evaluation O(qcut^2 N^2/4); FFT grid ~N qcut^2/pi points is the scalable route. A fixed G-point orbital grid reaches q=2 sqrt(G/N) and falls below balanced kF at N=2G.

**In the code:** research/o25-shell-band/shell_band.py on branch o25-shell-band-muse at b2bb2bf9a46206b8c8854c306718c9ed7ddc75f5; table and locked 256/10 prediction in its README.md.

**Other problems** (our inference, not tested): in 3D the mode count inside qcut grows as qcut^3 N/(6 pi^2)-like volume, so fixed shell counts shrink faster; on lattice models the analogue is a fixed number of momentum shells as the supercell grows.
