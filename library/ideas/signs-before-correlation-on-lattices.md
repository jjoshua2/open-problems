---
title: Get the signs right before tuning correlation factors
state: works
models: Hubbard, tJ
formulas: gutzwiller-doublon-holon-jastrow, hubbard-hamiltonian-convention
code: ed-hubbard-matrix-lanczos
carries_to: J1J2, HEG2D
carry_tried: partly
experiments: F-132, F-133, V-102, E-132
added: 2026-12-23, Claude
---

**The idea:** on a doped lattice a positive wavefunction can't get close, however good its amplitudes. Spend effort on the determinant or pairing sign first.

**Where it stands:** settled on 3x3 with exact states. Even the exact amplitudes with their signs removed give a poor energy, and a determinant with one Gutzwiller number beats every positive state by far. The fitted Gutzwiller number of a sign-free state is about twice the physical one, so don't carry it over. The 3x3 cell has nearly the filling of the 8x48 target per site (0.89 against 0.92). [The note](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md) says otherwise only because it compares a per-site with a per-spin number.

**Other problems** (partly tested, the rest is our inference): The electron-gas version is the same finding: once the amplitude is good, moving the nodes is what still helps. For J1-J2 compare the Marshall sign with the exact sign on 6x6.

**Not tried yet:** the same exact test for t-J and for J1-J2 with a Marshall sign, where it would show how much a learned sign can still gain.
