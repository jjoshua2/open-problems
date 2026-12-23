---
title: Wave function optimization in the variational Monte Carlo method
authors: S. Sorella
year: 2005
link: https://doi.org/10.1103/PhysRevB.71.241103
code: none given
code_licence:
models: HEG2D
systems: lattice models
energy_kind: variational
comparable: no, it is a method paper with no electron-gas energies
read: part
experiments: F-139, E-152, F-084
entries:
added: 2026-12-23, Claude
---

**Main result:** Adds second-derivative information to stochastic reconfiguration. The step solves $\gamma=B^{-1}f$ with $B=S^h+(1+\beta)G$ (Eqs. 5 to 9). $S^h$ is a double commutator, $G$ is the energy-weighted covariance and $\beta$ is a free choice: -1 drops G, 0 is the tangent-space quadratic, 1 is Newton. If B is not positive or the step is too long, $\mu S$ is added until the change in the normalized state is at most r (Eq. 11).

**What we use it for:** Cited in [RESIDUAL.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/RESIDUAL.md#L53) for optimizing several parts of a state together. Our joint orbital and amplitude step has the same structure with $\beta=0$. See [linear-method-joint-step](../formulas/linear-method-joint-step.md).

**Watch out for:** The kinetic metric that RESIDUAL.md uses, $\tfrac12\langle\nabla F_i\cdot\nabla F_j\rangle$ in Hartree units, is $S^h/2$ for real multiplicative amplitudes, so it is the $\beta=-1$ choice, not the full method. F-139 compared the two choices on small 3D cells and saw no difference. The overlap matrix S in this paper is a different object from that metric.
