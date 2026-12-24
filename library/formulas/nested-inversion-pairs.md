---
title: Nested inversion pairs give a highest-weight electron fluid at zero total momentum
origin: standard
source:
models: HEG2D
status: derived
checked_how: Codex, 2026-12-23. Q-06 signed spin raising with correlations and native free traces against real determinants at 64/10 and 128/10,11. See day/data/gasChecks.json.
code: nested-fluid
experiments: Q-06
carries_to: HEG3D, Hubbard
carry_tried: no
added: 2026-12-23, Codex
---

## Occupations and symmetry

Write $L$ for the matrix of simulation cell vectors as rows, in units of the Wigner–Seitz radius $r_s$ in bohr. The twist bits $b=(1,t)$, $t\in\{0,1\}$, impose the sign $(-1)^{b_j}$ when a particle crosses cell vector $L_j$. For each integer row vector $g$ with first entry nonnegative take

$$
k_g=2\pi(g+b/2)L^{-T},\qquad
\phi_g(y)=\big(\cos(k_g\cdot y),\,\sin(k_g\cdot y)\big).
$$

The inverse wave has index $-g-b$ and negative first entry. Each real pair spans both waves. Sort pairs by $|k_g|^2$ with a shared tie order. For even populations $u=N_\uparrow\ge d=N_\downarrow$, take the first $u/2$ pairs in the up determinant and the first $d/2$ in the down determinant. With up rows first the component is

$$
\Psi(X)=e^{J(X)}\det[\phi_g(y_i)]_{i\le u,\,g\in G_u}
                 \det[\phi_g(y_i)]_{i>u,\,g\in G_d}.
$$

Here $X$ contains $N=u+d$ scaled positions, $y_i$ is the scaled backflow coordinate for particle $i$, and $G_a$ denotes the first $a/2$ indices, each contributing two columns. The empty determinant is one. Require a symmetric dimensionless scalar $J$ and a permutation-equivariant map $y$, both independent of spin labels. For the stated boundary and momentum also require $J$ invariant and $y$ equivariant under global translations and single-particle cell wraps. Translating all positions rotates each column pair by a matrix of determinant one. A single wrap multiplies one row by the required sign.

## Spin proof

At fixed $X$ the occupied spin orbitals have common spatial values across spin assignments. Acting with $S^+$ replaces one occupied down orbital by its up copy, already occupied since $G_d\subseteq G_u$. Every term has identical columns. Equivalently, at $d>0$ choose a target spin component with $u+1$ up rows and regroup each preimage into the original up-first order. With rows numbered from zero,

$$
(S^+\Psi)(X)=\sum_{i=0}^{u}(-1)^{u-i}
 \Psi(x_0,\ldots,\widehat{x_i},\ldots,x_u,x_i,x_{u+1},\ldots,x_{N-1})=0.
$$

The hat omits the selected row. Moving it across $u-i$ rows supplies the fermion sign. For $d=0$ raising vanishes directly. Since $S^2=S^-S^++S_z(S_z+1)$ in units $\hbar=1$, the state has $S=S_z=(u-d)/2$. Balanced occupations give a singlet. Spin-dependent backflow or scalar factors require a new proof.

## Checks and limits

The [native orbitals](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/gasbuild.py#L14-L36) and [signed component test](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/gascheck.py#L25-L47) implement this argument. Q-06 found a largest relative raising residual below $1.3\times10^{-13}$ on six unsaturated parent examples. The denominator is the sum of absolute terms. Numerical checks sample configurations, while the proof requires the map symmetries everywhere. The 64/10 singlet and the minority of the 64/10 partially polarized trial have tied boundary shells. The tie choice can affect point symmetry and energy without changing total spin.

**Other problems** (our inference, untested) include a 3D gas with a half twist and a spin-independent Hubbard determinant with nested site-orbital subspaces. On a lattice, identify wavevectors modulo reciprocal vectors and handle self-inverse modes separately.
