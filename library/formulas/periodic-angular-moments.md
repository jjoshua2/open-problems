---
title: Smooth periodic pair vector, and the angular background of a uniform gas
origin: ours
source: 
models: HEG2D
status: derived
checked_how: metric condition, quartic coefficient sqrt(3)/2 and the uniform moments of both cells recomputed by quadrature, by Claude, 2026-12-23
code: periodic-cell26-geometry
experiments: F-080, F-081, F-092, V-062, F-078
added: 2026-12-23, Claude
---

$$
\zeta=\frac{Nb}\pi\sum_{\mathbf G\in S}\sin^2(\pi\mathbf G\cdot\mathbf x)\to N\pi|\mathbf x|^2,\qquad
\mathbf v=\frac b{2\pi}\sum_{\mathbf G\in S}\mathbf G\sin(2\pi\mathbf G\cdot\mathbf x)\to\mathbf x,\qquad b=\frac2{|S|g^2}
$$

$$
M_{\ell i}=\sum_{j\ne i}e^{-\zeta_{ij}/a^2}\left[\frac{\sqrt{N\pi}\,(v_x+iv_y)}a\right]^\ell,\qquad
\mu_\ell=(N-1)\int M^{(1)}_\ell\,d^2x=0\ \ \text{unless }n\text{ divides }\ell
$$

**Symbols:** positions in units of $\sqrt{\text{area}}$. $S$ is half of the shortest reciprocal star (2 vectors for the square, 3 for the triangle), $g$ its length without $2\pi$. Then $b\sum\mathbf G\mathbf G^T=I$. $\zeta$ is the squared distance in units of $r_s$ at short range. $\mu_\ell$ is the mean moment in a gas with no correlations, $M^{(1)}_\ell$ the term of one bond, $n$ the rotation order of the cell (4 or 6).

**Use it for:** any local bond-angle feature on a torus. Subtract $\mu_\ell$ from $M_{\ell i}$ before squaring. On the square, $\ell=4$ has a background that is not order: -0.1241, -0.5512, -0.7566 at $a=0.8,1.3,2$ for 26 electrons. On the triangle $\ell=6$ has -0.0138, -0.0541, -0.0331.

**Why it bit us:** angular terms trained on the triangle cost six times more kinetic energy on the square, mostly through this offset. Subtracting it recovered most of the loss, and the copied terms still lost to no term at all (F-080, F-092).

**Next order:** on the triangle $\zeta$ loses $\frac{26\pi^3}3\cdot\frac{\sqrt3}2|\mathbf x|^4$, the same in every direction. On the square it loses $\frac{26\pi^3}3(x^4+y^4)$, which depends on direction.

**The working feature** built from these is $\sum_i4|M_{\ell i}|^2/(4+|M_{\ell i}|^2)$ with $\ell=1$ (added) and $\ell=2$ (subtracted), scaled by $\sqrt{r_s/30}$ (V-062). It helped the portable analytic state at $r_s$ 30 and 50 and hurt the capped neural one (F-078).

**In the code:** [cell26.py geometry](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/cell26.py#L14-L27), [cell_bank.py local](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/cell_bank.py#L32-L60), [cell_center.py uniform](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/cell_center.py#L6-L14), [angular26.py harmonics](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/angular26.py#L4-L18).
