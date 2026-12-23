---
title: patunz/qmbl-j1j2-square: group-convolutional network for J1-J2
kind: wavefunction
origin: other
author: patunz (GitHub account)
link: https://github.com/patunz/qmbl-j1j2-square/tree/d6857bdf3625dacf6a652d5665fb841925540856
licence: Apache-2.0 (stated in the accepted entries; the repository page could not be opened)
models: J1J2
formulas:
tests: 4x4 exact-diagonalisation gate with relative error 4e-5, and two verifier scores per state, per the entries
experiments: E-136, O-40
added: 2026-12-23, Claude
---

**What it does:** NetKet's group-convolutional network over translations and point group, times the Marshall sign. Used for four accepted entries, three of them still the best variational value. See [patunz-2026-j1j2](../papers/patunz-2026-j1j2.md).

**How to use it:** take a checkpoint and continue at a nearby $J_2$ on the same lattice size. The entry points are `gcnn_sq.py:build_model` (8x8) and `gcnn_sq_l4.py:build_model` (12x12).

**Limits:** full symmetry averaging costs a factor of the group size, 1152 on 12x12. One training step took 20 seconds on an A100, so this is not a CPU project.
