---
title: Periodic localized orbitals and the crystal pair factor
origin: ours
source:
models: HEG2D, HEG3D
status: derived
checked_how: wrap signs, exchange sign, translation of the whole crystal and the unlike-spin contact slope (30 at 2D rs 30, 45 at 3D rs 90) from the packaged state tested numerically by Claude, 2026-12-23
code: periodic-crystal-state
experiments: V-013, V-077, E-016, F-121, E-012, F-004, E-114, V-081
added: 2026-12-23, Claude
---

$$
\varphi_R(x)=\sum_{\rm images}(\pm)\,e^{-a|x-R|^2/2}\,g^3(10-15g+6g^2),\qquad g=\mathrm{clip}\left[\frac{1-4|x-R|^2/L^2}{0.36},0,1\right]
$$

$$
u_s(x)=-\frac{1.3\,r_s}{6(d+s)}\left(1-\frac x{1.3}\right)_+^6+\sum_k(q_k+s\,p_k)\left(1+\frac{4x}{R_k}\right)\left(1-\frac x{R_k}\right)_+^4
$$

$$
\psi=\det\varphi^\uparrow\,\det\varphi^\downarrow\,\exp\sum_{i<j}u_{\sigma_i\sigma_j}(x_{ij})
$$

**Symbols:** $x$ in units of $r_s$, $R$ lattice sites, $a$ one shared precision, $L$ the shortest cell period, $(\pm)$ the boundary sign of the image, $s=+1$ for like and $-1$ for unlike spins. $R_k$ are nine fixed radii from 0.85 to 7.58 in 2D, and the first six (up to 3.04) in 3D.

**Holds when:** $u_s'(0)=r_s/(d+s)$ exactly, because each smooth basis function has zero slope at contact. Multiply a determinant only by factors that are symmetric in all electrons. A label-dependent harmonic factor would break exchange.

**Starting values:** the harmonic crystal gives $a\approx$ 1.5 at 2D $r_s=30$ and 3.5 at 3D $r_s=90$, growing roughly as $\sqrt{r_s}$. The projection onto the harmonic and cubic response is in [lattice/solve.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lattice/solve.py).

**In the code:** NumPy reference [lattice/state.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lattice/state.py#L36-L70), C++ [lattice/fermion.cpp](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lattice/fermion.cpp).
