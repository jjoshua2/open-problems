---
title: Computation of the high temperature Coulomb density matrix in periodic boundary conditions
authors: B. Militzer
year: 2009
link: https://arxiv.org/abs/0904.4282
code: none given
code_licence:
models: HEG3D
systems: 3D cubic cell; tests on the hydrogen atom and molecule
energy_kind: none
comparable: no, it is a method paper with no electron-gas energies
read: part
experiments: E-044, E-100
entries:
added: 2026-12-23, Claude
---

**Main result:** Builds a pair density matrix for path integrals that treats the direct Coulomb term and its periodic images at the same accuracy. The images enter as summed quantum corrections plus a background term (Eqs. 20 to 24), and the off-diagonal part is an expansion in the squared displacement (Eq. 14).

**What we use it for:** Contrast only. [HEG2D-laws](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-laws/README.md#L29) cites it to say that our $\mathrm{erf}(r/\ell)/r$ core is a smoothing choice and not a pair action. That statement is right.

**Watch out for:** All formulas used in it are three-dimensional. Do not take a 2D cusp or a 2D pair action from here.
