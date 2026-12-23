---
title: Smooth periodic distance, its gradient, and the Gaussian field built on them
origin: ours
source:
models: HEG2D, HEG3D
status: derived
checked_how: series against the exact arccos expansion, gradient by finite differences, and the whole 20-coefficient field against explicit sums over triples; tested numerically by Claude, 2026-12-23; C++ gradient and Laplacian agree with finite differences
code: heg-cpu-sampler, moved-node-evaluators, mixed-outer-layer
experiments: V-101, V-100, V-019, V-084, V-085, E-029, F-108
added: 2026-12-23, Claude
---

$$
v_a=1-\cos(kx_a),\qquad t_2=\frac1{k^2}\sum_a v_a,\qquad t_6=\frac1{k^2}\sum_a\left(v_a+\frac{v_a^2}{6}+\frac{2v_a^3}{45}\right)
$$

$$
s_a=\partial_a t_6=\frac{\sin(kx_a)}{k}\left(1+\frac{v_a}{3}+\frac{2v_a^2}{15}\right),\qquad f_w(x)=s\,e^{-t/w^2}
$$

**Symbols:** $x$ is a pair separation in units of $r_s$, $L$ the side of a square or cubic cell in the same units, $k=2\pi/L$, $a$ runs over the axes, $w$ is a width in units of $r_s$. $t$ is half a squared distance, not a distance.

**Holds when:** the cell is square or cubic. Near contact $t_2=x^2/2+O(x^4)$ and $t_6=x^2/2+O(x^8)$, so $t_6$ is much more isotropic. Both are smooth over the whole torus, so no minimum image and no cutoff is needed. Watch the factor of two: the oldest files use $e^{-t/w^2}$ and the later ones use $e^{-2t/w^2}$ for the same symbol. For a 60 degree triangular cell use the version with three reciprocal directions and the prefactor $2/(3k^2)$ in [spectra/tri.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/spectra/tri.py).

The first field used $t_2$ with $s_a=\sin(kx_a)/k$, widths 0.48, 0.68, 0.95 and 1.35, a pair sum per width and spin channel, and the [distinct neighbor contractions](distinct-neighbor-field.md). Its log factor is $\tanh$ of a centered sum of those terms.

**In the code:** second order field [state.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/state.py#L103-L124), C++ value, gradient and Laplacian [correction.h](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/correction.h), sixth order [unified/state.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/unified/state.py#L69-L79) and [lowq/portable.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lowq/portable.py#L8-L13). The sixth order form lowered the energy in 3D. In 2D the result was mixed (V-100).
