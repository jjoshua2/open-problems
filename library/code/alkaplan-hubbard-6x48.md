---
title: Stripe Slater-Jastrow-backflow states on 6x48 Hubbard, with GPU kernels
kind: wavefunction
origin: other
author: Alex Kaplan, with Devin
link: https://github.com/alkaplan/qmbl-hubbard-6x48/tree/1b9736ab4dc4c32c4b8c1bd28bdb5922a3dcd427/u8-nf132
licence: Apache-2.0
models: Hubbard
formulas: nearest-neighbour-backflow-hubbard
tests: its README reports local energies matching the VarBench Fortran code to 1e-14; we haven't run it
experiments: Q-10
added: 2026-12-23, Claude
---

**What it does:** Evaluates and optimises the 6x48, U=8, 1/12-hole state behind PR #30. It has a plain JAX version, a fast GPU version, the published starting parameters and both score cards.

**How to use it:** As a reference. A kernel of our own should reproduce its log psi and its -0.6727 before it moves to 8x48.

**Limits:** Fixed to 6x48. The GPU kernels need CuPy and an NVIDIA card.
