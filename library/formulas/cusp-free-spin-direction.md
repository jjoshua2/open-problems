---
title: One-parameter change of the spin Jastrow that keeps the cusp
origin: ours
source:
models: HEG2D, HEG3D
status: derived
checked_how: cusp algebra by hand, the stationary slope formula and the curvature formula on a 1D toy with nodes tested numerically by Claude, 2026-12-23; the forecast is a fit
code: spin-direction-patch
experiments: V-015, F-021, F-019, E-018, E-019, F-102, V-014
added: 2026-12-23, Claude
---

$$
\psi_t=\psi_0\,e^{tF},\qquad F=\sum_{i<j}\sigma_i\sigma_j f(x_{ij}),\qquad f(x)=\partial_ru_s(x;r)+\frac{x}{d^2-1}\left(1-\frac xc\right)_+^{10}
$$

$$
t_*\simeq-\frac{\langle\delta E\,\delta F+C\rangle}{\langle Q+2\,\delta E\,(\delta F)^2+4C\,\delta F\rangle},\qquad Q=K|\nabla F|^2,\quad C=K\nabla U\cdot\nabla F
$$

**Symbols:** $u_s=(u_\parallel-u_\perp)/2$ is the spin half-difference of the pair log amplitude, $r=r_s$, $x$ in units of $r_s$, $c$ the pair cutoff, $K=5\times10^5/(Nr_s^2)$ µHa. $E$ is the true local energy with $C=0$. If the parent carries a log factor $U$ that you integrate by parts, use $E=E_{base}+K|\nabla U|^2$ and the displayed $C$.

**Why the extra term:** in these units the cusp slopes are $r/(d+1)$ for like and $r/(d-1)$ for unlike spins, so $\partial_xu_s(0)=-r/(d^2-1)$. The second piece of $f$ cancels its $r$ derivative: $1/3$ in 2D, $1/8$ in 3D.

**Holds when:** the rule $t=-0.15(r_s-20)$ was fitted on plain transferred 2D squares from 26 to 114 electrons at $r_s$ 20 to 40, and the later forecast from 26/30 works in $\sqrt{r_s}$ (E-019). **Do not copy the number to an optimized parent**: the sign flips, because the parent's own spin Jastrow already contains the change (F-021, E-018). Always fit the one number on the target. In 3D the gain was not resolved (F-102).

**In the code:** direction and one-number refit [stiffness/spin_patch.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/stiffness/spin_patch.py#L9-L50), density slope of $t_*$ [origins/implicit.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/origins/implicit.py).
