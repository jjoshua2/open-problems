---
title: QMBL verifier (the official scorer)
kind: verifier
origin: other
author: quantum-many-body-leaderboard
link: https://github.com/quantum-many-body-leaderboard/verifier/tree/514417e5565deaa93fc34f7a2aaab73da1eeb9c8
licence: Apache-2.0
models: HEG2D, HEG3D, Hubbard, tJ, J1J2, Heisenberg, TFIsing, Impurity, Hchain
formulas:
tests: own test suite in tests/ (statistics, physics, isolation, adapters, matrix product states)
experiments: E-176, E-175
added: 2026-12-23, Claude
---

**What it does:** re-measures every entry. It builds the Hamiltonian from the instance file, runs its own Markov chains, and computes the local energy, error bars and convergence checks itself. Matrix product states are contracted exactly. Python with JAX and NetKet. Version 1.14.2 at this commit.

**How to use it:** `op_verify.py score` for one seed, `combine` for two, `mps-score` for matrix product states, `logpsi-check` to compare with your own $\log\psi$, `ed-gate` to test a state family on a small solved lattice. Its Ewald sum and forward-Laplacian kinetic energy are in `qrec_verify/continuum.py`, and may be reused under the licence.

**Limits:**
- Conventions to match: site $(x,y)$ has index `x * ly + y`; spins are +1 and -1; Hubbard states list the down orbitals first; electron positions are in bohr, spin-up first; electron-gas energies are hartree per electron.
- Impurity instances have no exact matrix-product route yet. Our proposal is verifier pull request 3, still open. Holstein is not supported.
- A `det:` file takes separate `phi_up` and `phi_dn`, so an unrestricted determinant works as it is.
- Budget is 65,536 samples for spins and 131,072 for fermions, whatever `--min-samples` you used at home.
- Versions differ in their gates. Quote the version with any score.
