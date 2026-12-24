---
title: Fermionic Wave Functions from Neural-Network Constrained Hidden States
authors: Javier Robledo Moreno, Giuseppe Carleo, Antoine Georges, James Stokes
year: 2022
link: https://doi.org/10.1073/pnas.2122059119
code: none given
code_licence: unknown
models: Hubbard
systems: 2D square lattice Hubbard (half-filled and doped)
energy_kind: variational
comparable: partly (check lattice size, boundary conditions, filling and U against QMBL Hubbard rows)
read: part
experiments:
entries:
added: 2026-12-24, Hubbard
---

**Main result:** Introduces Hidden Fermion Determinant States (HFDS): Slater determinants in an augmented Hilbert space containing extra "hidden" fermionic degrees of freedom, projected onto the physical space via a neural-network-parameterized constraint. Proven universal and improves over standard neural backflow on 2D Hubbard ground states.

**What we use it for:** CPU-friendly expressive fermionic ansatz for 2D Hubbard (and t-J) rows: because the physical orbital block stays fixed and only the hidden rows/columns depend on the configuration, each determinant evaluation can be structured as a compact Schur-complement / augmented-determinant update rather than a full multi-layer Transformer backflow.

**Watch out for:** Newer Transformer backflow architectures (Viteritti 2026, Gu 2025) generally outperform plain MLP-HFDS at the very top end on Hubbard, though HFDS is much cheaper to train on CPU and can be paired with symmetry projection.
