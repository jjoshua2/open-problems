---
title: Repeated backflow with a small three-electron layer and a capped move
origin: ours
source: taddei-2015, kwon-1993, lopez-rios-2006
models: HEG2D
status: checked
checked_how: Claude, 2026-12-23. The hand-written gradient and Laplacian equal the official verifier's forward Laplacian to 1e-13 on real samples, and finite differences of psi to 2e-5 per sample
code: iterated-backflow-trainer-2d
experiments:
carries_to: HEG3D, Hchain
carry_tried: no
added: 2026-12-23, Claude
---

$$
\Psi=e^{U}\det[\phi_k(X^{(3)}_i)]_\uparrow\det[\phi_k(X^{(3)}_i)]_\downarrow,\qquad X^{(l+1)}_i=X^{(l)}_i+C(\xi^{(l)}_i),\quad X^{(0)}=r
$$

$$
s_{ia}=\sum_j w^s_a(r_{ij}),\quad V_{ia}=\sum_j w^v_a(r_{ij})\,d_{ij},\quad T_{ia}=\sum_j w^t_a(r_{ij})\,(d_x^2-d_y^2,\;2d_xd_y)
$$

$$
h_i=\tanh\big(W[s,\;(PV)\!\cdot\!(QV),\;(P'T)\!\cdot\!(Q'T),\;V\!\cdot\!T\!\cdot\!V,\;h^{(l-1)}]+b\big),\quad
U\mathrel{+}=\sum_i u\cdot h_i+\sum_{i<j}u_2(r_{ij}),\quad
\xi_i=\sum_j\eta(r_{ij})d_{ij}+\sum_a(Bh_i)_aV_{ia}+\sum_a T'_{ia}V_{ia}
$$

$$
C(\xi)=\xi\,\big(1+(|\xi|/c)^4\big)^{-1/4},\qquad c=0.9\,r_s
$$

**Symbols:** all lengths in units of $r_s$. $d_{ij}$ is the nearest-image vector in the current coordinates $X^{(l)}$. Every radial weight has a like-spin and an unlike-spin part, made of 10 even Gaussians (spacing 0.7, width 0.6) times $(1-r^2/L_c^2)^3$, zero beyond half the cell. $T'$ is a linear mix of $T$. The first stage also has plane-wave pair and backflow terms (6 shells). 6 scalar, 6 vector and 4 tensor sums and 12 tanh units per stage.

**Holds when:** closed shells, zero twist, square cell. The contact slopes (1 and 1/3 per bohr) sit in one fixed pair term on the bare coordinates. Everything else is even in $r$, so both slopes are exact, which is not true of [the base state](sjb-base-state.md).

**The cap matters.** Without it one electron in a crowded spot can be moved by more than 2 $r_s$ (ordinary moves are 0.1 to 0.6), and a chain that starts there never leaves. See the log of N-09.

**Local energy without automatic differentiation:** with $J=\partial X/\partial r$ and $G=JJ^T$, the Laplacian of a pair sum needs only $\nabla f$, $\nabla^2f$ and $G_{ii}+G_{jj}-G_{ij}-G_{ij}^T$, and the determinant part needs $\sum F^\alpha_{ij}F^\beta_{ji}G_{i\alpha,j\beta}$. About 10 ms per sample per core for 58 electrons, 60 to 100 times faster than the generic route on a CPU.

**Other problems** (our inference, not tested): any closed-shell cell of the 2D gas as it stands, and 3D with solid harmonics in place of $T$. On a lattice the matching object is backflow that depends on the backflow of the neighbors.
