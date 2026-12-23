---
title: Exact energy after multiplying by a positive factor
origin: standard
source: toulouse-2007, umrigar-2005
models: HEG2D, HEG3D
status: checked
checked_how: all forms below against direct energies of a 1D periodic Hamiltonian whose reference state has zeros: errors 1e-15 for the identities, 1e-6 or less for the derivatives (finite difference limit); tested numerically by Claude, 2026-12-23. The two papers are background for the linear method, the identity is one integration by parts
code: heg-cpu-sampler, paired-bridge-estimators
experiments: V-101, E-152, E-157, V-083, F-031, E-149
added: 2026-12-23, Claude
---

$$
E[\psi e^u]=\frac{\langle e^{2u}(E_L+K|\nabla u|^2)\rangle_{\psi^2}}{\langle e^{2u}\rangle_{\psi^2}},\qquad K=\frac{10^6}{2Nr_s^2}\ \text{µHa per electron}
$$

If the samples or the local energy still belong to a state without its log factor $U$, and you add $V$:

$$
E[\psi e^{U+V}]=\frac{\langle e^{2V}(E_L[\psi]+K|\nabla U|^2+2K\nabla U\cdot\nabla V+K|\nabla V|^2)\rangle}{\langle e^{2V}\rangle}\quad\text{over }\psi^2e^{2U}
$$

Slope and curvature at $u=0$ along $tF$:

$$
\tfrac12E'=\mathrm{cov}(E_L,F),\qquad \tfrac12E''=K\langle|\nabla F|^2\rangle+2\langle\delta E_L\,(\delta F)^2\rangle
$$

**Symbols:** $E_L$ is the local energy of $\psi$ per electron in µHa, $\nabla$ the gradient over all coordinates in units of $r_s$, $\log|\psi|$ (not $\log|\psi|^2$) changes by $u$.

**Holds when:** $\psi$ is real, $u$ is real and smooth, and the cell is periodic. Nodes must not move. It needs no Laplacian of $u$ and no new determinant. The value inside the bracket is not the local energy of the new state, only its mean is right.

The overlap side of the same identity is in [reweighted-energy-and-overlap](reweighted-energy-and-overlap.md).

**Mistakes made here before:** leaving out $2K\nabla U\cdot\nabla V$ biases every comparison on a state that already has a correction, and the first screens on the dressed 74-electron state were thrown away for it. With a changed determinant, first move to the new determinant with its own local energy at a common amplitude, then apply the identity to the amplitude difference.

**In the code:** [theory.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/theory.py#L68-L90), training form [unified/projection.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/unified/projection.py#L26-L52).
