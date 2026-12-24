---
title: Beyond Variational Bias: Resolving Intertwined Orders in the Hubbard Model
authors: Luciano Loris Viteritti, Riccardo Rende, Christopher Roth, Anirvan Sengupta, Giuseppe Carleo, Antoine Georges
year: 2026
link: https://arxiv.org/abs/2604.21978
code: none given
code_licence: unknown
models: Hubbard
systems: 8x8 square lattice, periodic, U = 8, 28+28 electrons, t' = -0.2; and U = -8 without t'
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

**Tried on our states (2026-12-24, claim [X-hubbard-lattice-averaging](../../claims/X-hubbard-lattice-averaging.md)):** The paper's main idea for energies is to average the finished state over shifts and rotations. On its own cell (8x8, 28+28, U = 8, t' = -0.2) that gives it 0.0032 (shifts) and 0.0016 (rotations) per site for the determinant, ending at -0.74993, and -0.75058(1) for the Pfaffian, which is the listed value. On ours it gives 0.0007 to 0.0027 per site where stripes break the symmetry and nothing where the state is symmetric already. It adds to the two-body response.

**Changes:** 2026-12-24, Claude: energies and our test added.

**Read:** energies, symmetry averaging, extrapolation and pairing appendix.

**Our work on it:** claims [X-hubbard-lattice-averaging](../../claims/X-hubbard-lattice-averaging.md).
