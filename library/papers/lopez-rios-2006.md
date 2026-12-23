---
title: Inhomogeneous backflow transformations in quantum Monte Carlo
authors: P. Lopez Rios, A. Ma, N. D. Drummond, M. D. Towler and R. J. Needs
year: 2006
link: https://doi.org/10.1103/PhysRevE.74.066701
code: none given
code_licence:
models: HEG3D, atoms, molecules, solids
systems: electron gas: N 54 unpolarized, simple cubic, rs 0.5 1 2 5 10 20 (Table I)
energy_kind: variational, projected
comparable: yes in convention (hartree per electron, finite cell), but we have no 54-electron simple cubic entry
read: part
experiments:
entries:
added: 2026-12-23, Claude
---

**Main result:** General polynomial backflow with separate functions for equal and opposite spins, plus electron-nucleus terms for atoms and solids. In the 54-electron gas backflow keeps 99.5 to 99.7% of the correlation energy at the variational level. Read from arXiv 0801.0518.

**What we use it for:** **The contact rule for backflow** (Appendix A 1): the displacement function for equal spins must have zero slope at zero distance, or it spoils the cusp set by the Jastrow. For opposite spins the slope is free.

**Watch out for:**

- The base state we start from does not obey that rule. See [patunz-2026](patunz-2026.md) for the size of the effect in every checkpoint. Our own fix is described in [THEORY.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-tangent/THEORY.md).
- With the cutoff of Eq. (7) the rule reads $L_\eta c_1=C c_0$ for the coefficients of Eq. (8).
- Backflow for opposite spins is at least twice as strong as for equal spins at every density here. Using one function for both, as in [kwon-1998](kwon-1998.md), costs energy.
- Optimised on variance, not energy. Later neural states are lower: [pescia-2024](pescia-2024.md).
- The three-electron term gains more as density falls, but less than backflow at every rs tested.
