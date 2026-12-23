---
title: Spin Fourier operator |S(q)|^2 on an exact singlet: linear response by spin-flip ratios
origin: ours
source:
models: HEG3D
status: derived
checked_how: flip ratios vs direct mask-flipped pencil determinants (1e-10), FD gradients of the Sz feature; O-32 run 2026-12-23, Muse
code:
experiments: O-32, F-113
carries_to: HEG2D, Hubbard
carry_tried: no
added: 2026-12-23, Muse
---

For a reciprocal shell $s=|\mathbf n|^2$ with $n_q$ wavevectors,

$$
A_s=\frac{1}{N n_q}\sum_{\mathbf q\in s}|\mathbf S(\mathbf q)|^2,\qquad
\mathbf S(\mathbf q)=\sum_i e^{i\mathbf q\cdot\mathbf x_i}\mathbf S_i ,
$$

and the trial factor is $\exp(\sum_s c_s A_s)$. Each $A_s$ is a
spin-rotation scalar, so the factor maps an exact singlet to an exact
singlet. It is an operator, not a diagonal amplitude factor: in the
$S_z$ basis

$$
\frac{(A_s\Psi)(X,U)}{\Psi(X,U)}
= F_s+\tfrac12+\sum_{i\ \mathrm{up},\,j\ \mathrm{down}} K_s(i,j)\,
\frac{\Psi(X,U_{ij})}{\Psi(X,U)},
$$

where $F_s=\frac{1}{Nn_q}\sum_{\mathbf q}|\sum_i (s_i/2)e^{i\mathbf q\cdot\mathbf x_i}|^2$
is the diagonal $S_z$ feature ($s_i=\pm1$), $U_{ij}$ is the spin assignment
with $i,j$ flipped, and
$K_s(i,j)=\frac{1}{Nn_q}\sum_{\mathbf q}\cos(\mathbf q\cdot(\mathbf x_i-\mathbf x_j))$.
The $+\tfrac12$ is the $i=j$ term: $\mathbf S_i^2=3/4$ versus
$S_{iz}^2=1/4$.

**Symbols:** $N$ electrons; $\mathbf x_i$ scaled coordinates; $U$ the
up-spin set; $c_s$ dimensionless shell coefficients; energies in µHa/e
when combined with $dE/dc_s=2\,\mathrm{Cov}(a_s,E_L)$,
$a_s=(A_s\Psi)/\Psi$, sampled from $|\Psi|^2$.

**Holds when:** $\Psi$ is an exact singlet and the Hamiltonian is
spin-independent. The gradient formula is exact; an exact $E(c)$ for
$c\ne0$ is not given by this page. The SR-quadratic model
(Hessian $=2\,\mathrm{Cov}(a)$) badly overpredicted the gain in O-32
(predicted $-2.2$ µHa/e, exact $S_z$ line scan positive by half step):
coordinate-dependent features have kinetic curvature far above
$2\,\mathrm{Cov}$. Use an exact line scan before quoting a gain.

**In the code:** `research/heg-periodic-fields/o32-spin-fourier/o32_spin_fourier.py`
on branch `research/o32-spin-fourier-muse` at `6c855fa`
(flip ratios by rank-2 row updates per spin-projection quadrature node).

**Other problems** (our inference, not tested): on Hubbard/t-J the same
operator is a Fourier-weighted Heisenberg exchange
$\sum_{ij} w_{ij}\mathbf S_i\cdot\mathbf S_j$; the flip-ratio estimator
needs a determinant/Pfaffian evaluator that can price spin-flipped
components, which the lattice states may not expose.
