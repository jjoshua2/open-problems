---
title: Periodic Gaussian density field and the displacement made from it
origin: ours
source: 
models: HEG2D
status: derived
checked_how: Claude, 2026-12-23: Fourier and real-space forms agree to 1e-9 for b = 1 and 2 on random points. The pair-sum prefactors 4 pi/26 and pi/156 re-derived and compared with state_transfer.py lines 23 to 27.
code: mapped-state-adapter
experiments: V-039, V-042, E-039, E-040, V-043
added: 2026-12-23, Claude
---

$$
U_b(x)=\frac1b\sum_{q>0}e^{-|q|^2/(4b)}|\rho_q|^2+\text{const}
=\frac{2\pi}{N}\sum_{i,j}\sum_me^{-4\pi^2b\,|x_i-x_j+m|^2}+\text{const},
$$

$$
g_b=\frac{\nabla U_b}{192\pi^2b},\qquad
g_{b,i}=-\frac{\pi}{6N}\sum_{j\ne i,\,m}e^{-4\pi^2b|d|^2}\,d,\quad d=x_i-x_j+m .
$$

**Symbols:** $x$ in units of the box, $q$ integer vectors with one of each $\pm q$, $\rho_q=N^{-1/2}\sum_je^{2\pi iq\cdot x_j}$, $m$ periodic images. The Gaussian falls to $1/e$ at $L/(2\pi\sqrt b)$.

**Two traps**
- The factor $1/b$. The note for $b=1$ writes the sum without it. For other widths the real-space formula is $1/b$ times the plain Fourier sum. With the wrong one, coefficients are off by $b$.
- For other $N$, write $4\pi/26$, $\pi/156$ and $b\,N/26$ as in the transferred layer, which keeps the range fixed in units of $r_s$ (see [the scaling](effective-time-density-scaling.md)). Using $2\pi/N$ and fixed $b$ keeps it fixed in units of the box.

**Holds when:** each step must be a contraction for the inverse to exist. The code sums a bound on the derivative over the widths before accepting a field.

**In the code:** [the six-width field](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-transfer/state_transfer.py#L13-L27), [the contraction bound](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-coupled/finite_coupled.py#L5-L18).
