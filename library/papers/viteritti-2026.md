---
title: Beyond Variational Bias: Resolving Intertwined Orders in the Hubbard Model
authors: Luciano Loris Viteritti, Riccardo Rende, Christopher Roth, Anirvan Sengupta, Giuseppe Carleo, Antoine Georges
year: 2026
link: https://arxiv.org/abs/2604.21978
code: none given
code_licence: unknown
models: Hubbard
systems: 2D square lattice Hubbard at finite doping
energy_kind: variational
comparable: partly (exact lattice sizes and boundary conditions should be checked per row when benchmarking)
read: part
experiments:
entries:
added: 2026-12-24, Hubbard
---

**Main result:** Compares three Transformer backflow fermionic wave functions (Slater determinant, particle-hole counterpart, and Pfaffian) initialized without mean-field pretraining on the doped 2D Hubbard model. All three reach nearly degenerate state-of-the-art variational energies, and after symmetry restoration and variance reduction they converge to coexisting superconducting and stripe orders.

**What we use it for:** Candidate ground-state NQS ansatz family for 2D Hubbard rows: compact factored-attention Transformer backflow producing site-resolved orbitals inside a Slater or Pfaffian determinant, followed by a posteriori translational symmetry restoration and variance reduction.

**Watch out for:** Different backflow determinant bases (Slater vs. particle-hole vs. Pfaffian) can reach almost identical energies while favoring different competing orders unless symmetry restoration and variance reduction are applied.
