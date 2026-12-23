---
title: Small exact solutions as rows and as tests
state: works
models: Hubbard, J1J2, Heisenberg, TFIsing, Holstein
formulas: hubbard-hamiltonian-convention, spin-models-pauli-units, transverse-field-ising-convention, holstein-polaron-convention
code: ed-hubbard-matrix-lanczos, ed-spin-lanczos, holstein-exact-diagonalisation, marshall-rbm-j1j2
carries_to: tJ, Impurity, Hchain, HEG2D
carry_tried: partly
experiments: E-129, E-135, E-138, E-139, E-140, V-104
added: 2026-12-23, Claude
---

**The idea:** solve a cell exactly once and use it for ever: as the exact row, and to test every kernel, sampler and sign rule before a large run.

**Where it stands:** done for 4x4 open Hubbard, 6x6 J1-J2 at 0.35, small Ising and Heisenberg cells and 19 Holstein chains. Two published DMRG extrapolations for Hubbard turned out to lie below the exact energy, a reminder that extrapolated is not a bound. An exact row closes a cell: a lookup-table entry there can't be a record. The Holstein results can't be entered because the verifier has no phonons.

**Other problems** (partly tested, the rest is our inference): Done for Hubbard, J1-J2, Ising and Holstein. Electron-gas kernels lack such a test: two or three electrons in a small box can be solved to high accuracy and would check signs, cusps and Ewald terms together.

**Not tried yet:** a t-J cell of our own (18 or 20 sites) with the full ground state saved, as a test for the six-term state.
