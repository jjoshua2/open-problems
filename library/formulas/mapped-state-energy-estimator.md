---
title: Energy of a wavefunction moved by a coordinate map, on draws from the original
origin: standard
source: xie-2023
models: HEG2D, HEG3D
status: checked
checked_how: Claude, 2026-12-23: re-derived; both forms and the pointwise Hessian agree with a direct integral over output points on a two-coordinate periodic test problem (relative error under 1e-6). Compared with transport.py lines 38 to 59, generate.py lines 64 to 93, local.py lines 12 to 36 and point_balance.py lines 39 to 43.
code: response-polynomials, mapped-state-adapter
experiments: E-163, F-038, F-062, F-063
added: 2026-12-23, Claude
---

Trial: $\Psi(y)=\Psi_0(x)\,e^{A(x)}$ with $y=T(x)$. For draws from $|\Psi_0|^2$ use the weight

$$
w=|\det J|\,e^{2A},\qquad J_{ab}=\partial y_a/\partial x_b ,
$$

and the energy per electron (gradient form)

$$
e=e_0+\frac{V(y)-V(x)}{N}+\frac{|J^{-T}(u+q)|^2-|u|^2-u\cdot\nabla\log|\det J|-2u\cdot q}{2NL^2}.
$$

**A second form** uses the Laplacian of the original state, with $W=\nabla^2\log|\Psi_0|+uu^T$ and $B=J^{-1}J^{-T}$. It removes the $|u|^2$ that blows up at nodes:

$$
e'=e_0+\frac{V(y)-V(x)}{N}+\frac{-(B-1):W-u\cdot\Delta_y x+q^TBq}{2NL^2}.
$$

**Pointwise check.** The log Hessian at the output is

$$
H_y=J^{-T}\Big[\nabla^2\log|\Psi_0|+\nabla^2A-\sum_i r_i\nabla^2 y_i\Big]J^{-1},\qquad r=J^{-T}(u+q),
$$

and the local kinetic energy is $-(\mathrm{tr}\,H_y+|r|^2)/(2NL^2)$.

**Symbols:** $x,y$ in units of the box side $L$ (bohr), $u=\nabla\log|\Psi_0|$, $q=\nabla A$, all gradients with respect to $x$. $e_0$ is the ordinary local energy of $\Psi_0$ per electron, $V$ the total bare Coulomb energy, both in hartree.

**Holds when:** the map is one to one and periodic. The first two forms are correct only after averaging with $w$. A single value is not a local energy, so don't use their spread as a local-energy variance.

**Watch out for**
- $\log|\det J|$ belongs in $w$. It enters $\Psi$ only if you put it there. Xie, Zhang and Wang (Eq. 8) do, to keep a whole set of states orthonormal. For one ground state, $A=-\tfrac12\log|\det J|$ makes $w=1$ and raised the energy (F-038).
- $A$ and its gradient are taken at the starting point $x$, and the whole wavefunction moves. Moving only the determinant is a different state (F-062).
- For steps in sequence, carry $u$ and $q$ with $J_j^{-T}$ and the integration-by-parts vector with $J_j$.

**In the code:** [gradient form](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-transfer/transport.py#L38-L59), [with amplitude coefficients](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-hierarchy/generate.py#L64-L93), [Laplacian form](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-mixed/local.py#L12-L36), [pointwise Hessian](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-balance/point_balance.py#L39-L43).
