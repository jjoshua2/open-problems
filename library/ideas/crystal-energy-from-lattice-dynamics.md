---
title: Start crystal states from the harmonic lattice and its cubic response
state: mixed
models: HEG2D, HEG3D
formulas: crystal-energy-expansion, crystal-orbitals-and-pair-factor
code: coulomb-crystal-phonons
experiments: E-120, V-081, F-122
added: 2026-12-23, Claude
---

**The idea:** phonons give the width of the localized orbitals, a filtered cubic force gives the first correction to the harmonic state, and perturbation theory gives the energy to compare with.

**Where it stands:** the finite-cell energies are exact in what they cover and were confirmed by a second program. They give a 2D anharmonic coefficient that a 2016 review lists as unknown. One exponential filter captures nearly the whole cubic gain, and a second one made the finite-density energy worse (F-122). The labeled state itself was replaced by the antisymmetric crystal.

**Not tried yet:** using the finite-cell expansion as a size correction for crystal energies.
