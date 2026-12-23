---
title: Separate weights for hopping and exchange instead of plain Lanczos steps
state: works
models: tJ
formulas: hopping-exchange-krylov-basis, projected-dwave-pair-determinant, tj-hamiltonian-convention
code: tj-krylov-basis-state, tj-agp-vmc
carries_to: Hubbard, J1J2, HEG2D
carry_tried: no
experiments: E-134, F-134, V-103
added: 2026-12-23, Claude
---

**The idea:** two Lanczos steps give $H$ one weight per power. Hopping and exchange have different scales, so give each its own weight: six terms from the same two-step paths, at no extra cost.

**Where it stands:** our best t-J energy at 8x8 with 8 holes, by our own sampling with weights fitted on a separate sample. It is below the published variational value and the competing entry, and still above the projected fixed-node value. No official run exists. The Hamiltonian, the density term and the per-site unit match Sorella et al. 2002, so the comparison is sound. The basis functions pass a brute-force test.

**Other problems** (our inference, not tested): Give each part of the Hamiltonian its own weight: hopping and double occupancy for Hubbard, J1 and J2 bonds for J1-J2. In the gas, kinetic and Coulomb parts already get separate weights in [the outer amplitude rule](outer-amplitude-shape.md).

**Not tried yet:**

- a verifier run: it needs a kernel that shares the two-step work between neighbours,
- how much the split gains over plain two-step Lanczos on the **same** base state. The notes compare with someone else's state only,
- the same split for Hubbard, hopping against double occupancy.
