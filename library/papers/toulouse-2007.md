---
title: Optimization of quantum Monte Carlo wave functions by energy minimization
authors: J. Toulouse, C. J. Umrigar
year: 2007
link: https://doi.org/10.1063/1.2437215
code: none given
code_licence:
models: HEG2D
systems: C2 molecule
energy_kind: variational
comparable: no, it is a method paper with no electron-gas energies
read: part
experiments: E-152, E-153, E-150, F-139
entries:
added: 2026-12-23, Claude
---

**Main result:** Compares the Newton, linear and perturbative methods. The linear method expands the normalized state to first order in all parameters and solves a small generalized eigenvalue problem (Eq. 28) with overlap and Hamiltonian estimators in Eqs. 53 and 54. Eqs. 32 to 34 rescale the step for nonlinear parameters. Newton and linear work for all parameter types.

**What we use it for:** Named in [joint/README.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/joint/README.md#L40) as precedent for updating orbitals and amplitude together, and in [ADJUST.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/ADJUST.md#L27) and [RESIDUAL.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/RESIDUAL.md#L53). All three descriptions are fair. The formula, our version of it and the differences are in [linear-method-joint-step](../formulas/linear-method-joint-step.md).

**Watch out for:** The authors say in Sec. IV B not to symmetrize the Hamiltonian matrix, because the plain estimator has no noise when the tangent space holds an exact state. Our joint step does symmetrize it, and it also drops the eigenvalue shift. The formula page measures what that costs in a toy problem.
