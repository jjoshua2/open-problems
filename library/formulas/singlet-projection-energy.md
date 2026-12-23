---
title: Energy of a total-spin singlet built on a polarized state
origin: ours
source:
models: HEG2D, HEG3D
status: derived
checked_how: norm and squared gradient against the exact singlet projector for 4, 6 and 8 spins, by an independent program: differences below 3e-10; matching sum to the same accuracy; collinear limit 1/(m+1) and zero derivative; tested numerically by Claude, 2026-12-23
code: singlet-projection
experiments: V-001, E-148, E-147, E-146, E-006, V-072, F-137
carries_to: Hubbard, J1J2, tJ
carry_tried: no
added: 2026-12-23, Claude
---

$$
B=P_0\bigotimes_i\begin{pmatrix}\cos(\theta_i/2)\\ \sin(\theta_i/2)\end{pmatrix},\qquad
E[FB]=\frac{\langle W\,E_L[F]+K\,T\rangle_{F^2}}{\langle W\rangle_{F^2}},\qquad W=\|B\|^2,\quad T=\sum_\alpha\|\partial_\alpha B\|^2
$$

As a sum over all perfect matchings $M$ of the $N=2m$ electrons:

$$
W=\frac{1}{(m+1)!}\sum_Mf_M^2,\qquad T=\frac1{(m+1)!}\sum_M\|\nabla f_M\|^2,\qquad f_M=\prod_{ij\in M}\sin\frac{\theta_j-\theta_i}2
$$

For production, integrate over unit vectors $(a,b,d)$:

$$
W=m_N\langle L\rangle,\qquad T=\frac{m_N}4\left\langle L\left[(1+\beta)\sum_ip_i^2(DD^T)_{ii}-\beta\,p^TDD^Tp-v^TDD^Tv\right]\right\rangle
$$

**Symbols:** $F$ is a real, fully antisymmetric spatial state of $N$ like-spin electrons. $\theta_i$ is a spin angle that depends on the positions, $D_{i\alpha}=\partial_\alpha\theta_i$. $P_0$ projects on total spin zero. $A_i=a+i(b\sin\theta_i+d\cos\theta_i)$, $L=\prod_iA_i$, $p_i=1/A_i$, $v_i=p_i(b\cos\theta_i-d\sin\theta_i)$, $\beta=1/(N+1)$, $K=5\times10^5/(Nr_s^2)$ µHa per electron. Take real parts after summing. $m_N=\Gamma(\tfrac N2+\tfrac32)/[\Gamma(\tfrac32)\Gamma(\tfrac N2+2)]$.

**Holds when:** the angle map is permutation equivariant. The identity is exact even if $F$ is not an eigenstate. Two limits to know: at any collinear balanced pattern $W=1/(m+1)$ and $T=0$, and all spatial zeros of $F$ survive, which is what limits the energy now (Q-06). If the amplitude changes too, $F\to e^uF$, weight by $e^{2u}$ and add $K(W|\nabla u|^2+\nabla W\cdot\nabla u)$ to the numerator. If the angle winds, an odd winding flips the boundary sign, so the singlet lives at a different twist than its parent.

**Exact quadrature:** $N/4+1$ Gauss-Jacobi nodes in $a^2$ and $N/2+1$ azimuths integrate the polynomial exactly. The faster 16 by 12 rule is only good for long-wave angles.

**In the code:** [spinsector/deep.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/spinsector/deep.py#L4-L22), with the norm gradient [winding/double.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/double.py#L11-L33), matchings [winding/matching.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/matching.py#L4-L25).

**Other problems** (our inference, not tested): the rotation acts on spin labels only, so the formula stays. The spatial part becomes the lattice determinant.
