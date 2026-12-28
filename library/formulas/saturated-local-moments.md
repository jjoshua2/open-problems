---
title: Bounded scalar products of local angular moments through degree four
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex, 2026-12-28. Tested explicit image sums, symmetries and contact limits. Repeated gains on size 128 with three sampling kernels.
code: angular-derivatives-heg, angular-fit-panels
experiments:
experiment_log: X-heg-flex-tail
carries_to: HEG3D
carry_tried: no
added: 2026-12-28, Codex
---

Use dimensionless coordinates in units of $r_s$, area $N\pi$, and triangular spacing $a$ with $a^2=2\pi/\sqrt3$. For neighbor displacement $x_j-x_i$ put $u=|x_j-x_i|^2/a^2$, $\theta=\arg(x_j-x_i)$. With radial index $p=0,1,2$ and harmonic $|m|\le6$ use

$$
 f_p(u)=u^2[(4-u)_+/3]^3e^{1-u}(u-1)^p,\quad
 H_{mp}(i)=\sum_{j\ne i} f_p(u)e^{im\theta}-
 \delta_{m0}(1-1/N)a^2\int_0^4 f_p(u)\,du .
$$

The second term removes the uniform uncorrelated mean. Require one unambiguous image throughout the support. The radial function and its first two spatial derivatives vanish at contact and cutoff. At each center take real products of at most four H with angular indices summing to zero. Sum each product over i to give a component of O. Retain one representative of permutations and complex conjugation. Repeated neighbor labels are allowed. Degree counts factors and cannot identify a pure particle count. [Earlier related features](angular-neighbor-features-2d.md) used another normalization and explicitly subtracted repeats.

Multiply the many-body amplitude by $\exp J$, $J=L\tanh[(v^\top O-c)/L]$ with fitted coefficients v and center c and cap L. The square ratio lies in $[e^{-2L},e^{2L}]$. This spin-independent invariant preserves all zeros. The cap acts on the whole sum and does not guarantee size extensivity. [Basis enumeration](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/wide.py#L25-L63) · [model choices](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/wide.md). In 3D, replacing circle harmonics with spherical tensors coupled to angular momentum zero is our inference, untested.
