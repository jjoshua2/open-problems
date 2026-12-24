---
title: Exact singlet projection of a collinear Slater determinant
origin: ours
source:
models: HEG2D, HEG3D
status: derived
checked_how: Codex Q-06, 2026-12-23, compared the full eight-electron spin vector with the orthogonal nullspace projection and tested BCC54 crossings in release/data/checks.json
code: projected-slater-kernel
experiments: Q-06
carries_to: Hubbard
carry_tried: no
added: 2026-12-23, Codex
---

$$
\Psi_0(X,\sigma)=\epsilon_\sigma e^{U(X)}D,\qquad
D=\int_0^1\det M(t)\,dt,\qquad
M(t)=[A,\ (P_d-tI_N)B].
$$

**Derivation and conventions**

The Q-06 proposal starts with \(N=2m\) electrons, \(m\) up orbitals and \(m\) down orbitals. For each balanced measured spin string \(\sigma\), sort electrons up first, down second. Restore the parity \(\epsilon_\sigma\) of this permutation when comparing components in fixed particle order. The dimensionless \(N\times m\) orbital tables \(A,B\) evaluate the up and down orbital sets on **all** rows in that order. \(P_d=\mathrm{diag}(0_m,I_m)\) selects down rows and \(I_j\) is the identity of size \(j\). The coordinates \(X\) are in units of \(r_s\) bohr, with \(r_s\) the density parameter. A common permutation-equivariant spin-independent backflow can supply the orbital arguments. The dimensionless log envelope \(U\) is symmetric and spin independent.

Both ends have spin component \(S_z=0\), so the two Euler rotations about \(z\) contribute unit phases. For the remaining angle \(\beta\), put \(c=\cos(\beta/2)\), \(s=\sin(\beta/2)\). The rotated rows are \([cA_u,-sB_u]\) and \([sA_d,cB_d]\), with subscripts denoting measured spin. Divide up rows by \(c\), down rows by \(s\), and multiply the last \(m\) columns by \(cs\). The determinant is unchanged, the new rows give \(M(t)\), and the normalized measure is \(dt=\sin(\beta)d\beta/2\) for \(t=s^2\). Extend continuously at the endpoints.

Only \(m\) columns vary linearly. Gauss–Legendre order \(\lceil(m+1)/2\rceil\) therefore suffices in exact arithmetic, giving 14, 17, 28 and 33 points for 54, 64, 108 and 128 electrons. The reduction assumes a collinear parent. A noncollinear 120-degree texture requires a separate derivation. An arbitrary spin-label-dependent envelope after projection can spoil the singlet.

**Full spin check**

In the fixed-order basis of up sets \(S\) of size \(m\), the raising operator has entries \(R_{TS}=\mathbf 1_{S\subset T}\) for up sets \(T\) of size \(m+1\), with \(\hbar=1\). At \(S_z=0\) its kernel is exactly the singlet space. For an orthonormal real kernel basis \(Q\) and parent vector \(v\) from \(t=0\), compare all components with \(QQ^\top v\). The [eight-electron test](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/release/check.py#L30-L60) includes localized Gaussians, a scalar cusp and backflow. The [saved results](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/release/data/checks.json) give 14 kernel dimensions among 70 components, relative vector error \(1.19\times10^{-15}\) or less and relative raising residual below \(8.3\times10^{-16}\).

**In the code**

The [direct kernel](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/release/kernel.cpp#L13-L78) sums signed contributions. This integral permits unequal opposite-spin rows at spatial coincidence. For the earlier factorized family see [the spin texture multiplying one polarized determinant](singlet-projection-energy.md). The BCC54 crossing in the same saved results also retains finite projected amplitude at a separated polarized zero. The [2D crossing test](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/crossing.py#L8-L65) follows opposite-spin exchanges using the complementary polarized parent twist to match the final winding sector. At [six selected roots](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/data/released2.json) across 64 and 128, projected magnitudes exceeded 0.99 times the larger of the two nearby endpoint magnitudes, with raising residuals below \(1.5\times10^{-13}\). The normalization is local to each short bracket. These checks establish a change of nodes on the tested paths. Its energy effect needs sampling.

**Other problems**

Our inference for Hubbard is to replace spatial orbitals by site tables, preserve the fixed fermion order when sites are doubly occupied and retest the raising operator in the chosen occupation basis.
