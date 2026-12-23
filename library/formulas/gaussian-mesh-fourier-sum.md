---
title: Sum over reciprocal vectors on a grid with a Gaussian window
origin: paper
source: shamshirgar-2021
models: HEG2D
status: checked
checked_how: 2026-12-23 Claude. Compared Eqs. 3.8 to 3.12 with wave_mesh.py. My own version of the same steps matched a direct reciprocal sum for 26 random points to 4e-14.
code: particle-mesh-flow
experiments: E-166
added: 2026-12-23, Claude
---

To get $\tfrac12\sum_qC_q|\rho_q|^2$ and its gradients for N points in $O(N\log N)$, spread each point on a grid with a normalized Gaussian of width w, transform, and divide the window out:

$$
g(u)=\frac{1}{\pi w^2}e^{-u^2/w^2},\qquad
\hat\rho_q=e^{-q^2w^2/4}\rho_q,\qquad
\frac12\sum_qC_q|\rho_q|^2=\frac12\sum_qC_q\,e^{q^2w^2/2}\,|\hat\rho_q|^2 .
$$

Transform $C_qe^{q^2w^2/2}\hat\rho_q$ back and gather with g for the potential at each point, or with $\nabla g$ for the force.

**Symbols:** 2D square cell of side $\sqrt{\pi N}$ in units of $r_s$. The sum runs over all q including both signs, so the factor one half is needed. The term with a particle and itself, $\tfrac12N\sum_qC_q$, must be removed separately.

**Holds when:** $C_q$ falls faster than $e^{-q^2w^2/2}$. Our filter carries $e^{-q^2/4}$, which needs $w^2<1/2$. The Coulomb kernel alone does not qualify, so use it only together with an Ewald split. Grid step .16 and cutoff at 6 widths with $w=.5$ give errors near $10^{-13}$.

**In the code:** [wave_mesh.py lines 12 to 47](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/wave_mesh.py#L12-L47). The deconvolution is on line 29 as $\exp[-(1-2w^2)q^2/4]$, which contains the filter's own $e^{-q^2/4}$.

**Cheaper window:** the paper finds that another window reaches the same error with about half the support of a Gaussian. We have not tried it.
