---
title: Mean-field determinants as first entries on empty rows
state: works
models: HEG2D, HEG3D, Hchain, Hubbard
formulas: plane-wave-hartree-fock-energy, hydrogen-chain-gaussian-basis, gutzwiller-doublon-holon-jastrow
code: mean-field-determinant-builders
experiments: E-128, E-145, F-136, V-102
added: 2026-12-23, Claude
---

**The idea:** a row without any variational value takes the first valid state. A plane-wave or Hartree-Fock determinant is valid, instant and can't fail a convergence gate badly.

**Where it stands:** passed our own verifier runs everywhere it was tried. They fall to any correlated state. For hydrogen the missing correlation is 0.008 to 0.039 hartree per atom, not the 0.1 to 0.3 our README files say, so a modest Jastrow or DMRG step would already matter. Spin-broken determinants give nothing.

**Not tried yet:** a Jastrow factor on the hydrogen determinants, or DMRG with a factorised Hamiltonian (O-43).
