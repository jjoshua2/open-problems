---
title: Spin angles that follow the electrons, their cost, and a one-axis estimate
origin: ours
source:
models: HEG2D, HEG3D
status: derived
checked_how: cancellation at the perfect triangular lattice, the Bragg weight identity and the one-axis estimate against exact projection on random near-collinear 64-spin sets (2 percent low on average) tested numerically by Claude, 2026-12-23
code: singlet-projection
experiments: O-44, E-001, F-001, F-002, F-109, E-146, E-002, E-003, V-001
added: 2026-12-23, Claude
---

$$
\theta_i=q\cdot Y_i+\lambda v_i,\qquad v_i=\sum_{G\in\star/2}\frac{q\cdot G}{G^2}\,\mathrm{Im}\left[e^{iG\cdot Y_i}\frac1N\sum_je^{-iG\cdot Y_j}\right]
$$

$$
\lambda_*=-\frac{\langle\nabla(q\cdot Y):\nabla v\rangle}{\langle\|\nabla v\|^2\rangle},\qquad
\eta=\frac{4r_s^2\,\Delta E}{5\times10^5\,q^2}
$$

One-axis estimate of the projected cost $T/W$, with $\alpha=\tfrac12\arg\sum_ie^{2i\theta_i}$, $\bar J$ the Jacobian minus its mean row, $D=\bar J\bar J^T$, and $\phi$ on $N+1$ equal steps of $[0,\pi)$:

$$
z_i=\cos\phi+i\sin\phi\cos(\theta_i-\alpha),\quad u_i=\frac{\sin\phi\,\sin(\theta_i-\alpha)}{z_i},\quad
\frac TW\approx\frac{\mathrm{Re}\sum_\phi\prod_iz_i\left[\sum_i(z_i^*/z_i+u_i^2)D_{ii}-u^TDu\right]}{4\,\mathrm{Re}\sum_\phi\prod_iz_i}
$$

**Symbols:** $q$ the winding vector (smallest reciprocal vector of the cell), $Y$ the positions after smooth pair maps, $G$ half of the first Bragg star with $h$ vectors, $\Delta E$ the cost in µHa per electron over the polarized parent. $\eta=1$ means a bare rigid winding before projection.

**Holds when:** the parent is a crystal aligned with the cell. On a perfect lattice $dv_i=(h/d)\,q\cdot(dY_i-d\bar Y)$, so $\lambda=-d/h$ cancels all relative motion: $-2/3$ for the triangular star and $-1/2$ for the BCC (110) star. The fitted values, $-0.96$ and $-0.645$, are larger because the Bragg weight is reduced by motion. For $Y=X$ the numerator is $\sum_G(q\cdot G)^2(|\rho_G|^2-N)/(NG^2)$. In a fluid the correction costs energy (F-002).

$\eta\approx0.42$ was measured for one trained four-step map at 64 and 128 electrons, $r_s=32$. It describes that family. It is not the spin stiffness of the electron gas, and since $q^2\propto1/N$ the cost per electron vanishes with size by construction. The one-axis estimate is for training only. No reported energy uses it.

**In the code:** angle map [winding/lock.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/lock.py#L3-L26), one-axis [winding/axis.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/axis.py#L4-L15), pair maps [spinsector/train.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/spinsector/train.py).

**Changes:** 2026-12-23, Muse (O-44): one-axis estimate tested as a training objective vs exact S=0 projection at N=12, 30 random textures: curve correlation 0.922, gradient-sign agreement 0.842, surrogate optimum captures 83.5% of exact gain vs lambda=0, median relative penalty 3.1%, 3/30 worse than start. Usable for training, confirm with full projection. Code: branch o44-one-axis-muse @ 00f1cb5, research/o44-one-axis/.
