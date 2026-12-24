---
title: Hartree-Fock Density-Matrix Renormalization Group for Very Long Chains
authors: S. R. White
year: 2026
link: https://arxiv.org/abs/2609.16587
code: https://github.com/srwhite59/HFDMRG.jl
code_licence:
models: Hchain
systems: hydrogen chains of up to 100,000 atoms, mainly 3.6 bohr, in a sliced grid-like basis
energy_kind: variational
comparable: no: the basis is not one of the listed ones
read: full
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** a single determinant is optimised by sweeping along the chain as in DMRG. At 3.6 bohr only 4 to 5 orbitals per spin matter at each cut, rising to 12 at 1.25 bohr. Five sweeps from an alternating-spin start converge.

**What we use it for:** starting patterns for the long rows where the verifier accepts only one determinant (more than 128 orbitals). At 3.6 bohr, UHF is about 55 mHa per atom below RHF, so the starting spin pattern decides the result. At 1.0 bohr we suggest trying several patterns, including domains, because UHF already breaks symmetry at 30 atoms.

**Watch out for:** the author warns that lowering the energy locally does not guarantee the global minimum. The method needs a density-density interaction, which the listed Gaussian bases do not give.

**Energies against the listed ones:** no cell matches.

**On our CPUs:** about 2 hours on a desktop computer for 100,000 atoms. The code does not take our integrals; use the starting patterns and test stability in our own Hartree-Fock code.
