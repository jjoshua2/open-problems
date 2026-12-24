---
title: Quadratic charge and Bragg-triangle coefficients on a transferable triangular mesh
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex checked values and derivatives against direct products and finite differences at 64 and 128 electrons on 2026-12-23
code: triangular-charge-fields
experiments: Q-06
carries_to: Hubbard
carry_tried: no
added: 2026-12-23, Codex
---

For $N$ particles with positions $x_i$ in units of $r_s$, set $\rho_q=\sum_i e^{i q\cdot x_i}$. Wavevectors are reciprocal to the scaled simulation cell. Write $\mathcal G$ for three independent inversion representatives of the triangular first Bragg star of radius g. Add the following real term to the log amplitude.

$$
u=\sum_{q>0}\frac{a(q)|\rho_q|^2}{N |q|^{3/2}}+
\sum_{G\in\mathcal G}\sum_{\{k,l\}:k+l=-G}
\frac{b(k,l;G)\operatorname{Re}(\rho_k\rho_l\rho_G)}
{N^2(1+\delta_{kl})}.
$$

Here $q>0$ denotes one member of each pair of opposite wavevectors. All legs are nonzero with lengths at most $1.3g$. The triangular leg pair is unordered. The Kronecker symbol gives half weight for equal legs. Every product carries zero momentum, is symmetric in the particles, and preserves existing spatial zeros and total spin. It includes repeated particle indices. This is a selected [bispectrum](density-triangles.md).

For a, fold $q/g$ to a 30 degree wedge by triangular point symmetry. For b, use absolute longitudinal and transverse components of $(k-l)/(2g)$ relative to G. Interpolate the fitted coefficients linearly on the triangulated knots of the source cell and extend by nearest value outside the hull. The first transfer kept the 64-electron fit at $r_s=32$ fixed on both 128-electron twists. The 128-specific fit has many more independent knots because of the skew cell. The powers of N and q are parameter conventions. Their utility away from those cells requires further tests.

See [mesh and interpolation](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/densities.py#L12-L99), [product derivatives](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/fourier.cpp#L9-L76) and [numerical comparisons](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/data/densityChecks.json).

**Other problems**

Our inference for Hubbard is to substitute site occupation modes and choose the charge ordering star of the lattice. The continuum gradient metric would need a hopping analogue.
