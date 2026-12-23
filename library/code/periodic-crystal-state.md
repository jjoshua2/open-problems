---
title: Periodic antisymmetric crystal state for 54 electrons in 3D and 64 in 2D
kind: wavefunction
origin: ours
author: ChatGPT Codex
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lattice/state.py
licence: Apache-2.0
models: HEG2D, HEG3D
formulas: crystal-orbitals-and-pair-factor, translation-projected-energy
tests: wrap signs, exchange, whole-crystal shift and unlike-spin contact slope (Claude 2026-12-23); native parity in lattice/data/portable.json
experiments: V-013, V-077, E-016, F-121, V-094, V-092
added: 2026-12-23, Claude
---

**What it does:** `make(3, 90)` or `make(2, 30, "zigzag")` returns sign and log amplitude of the pinned state in NumPy. Orders in 2D: stripe (default), zigzag, half, block. Native sampler and gradients: [lattice/fermion.cpp](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lattice/fermion.cpp). Fit from the harmonic crystal, then VMC: [lattice/solve.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lattice/solve.py). Three-sublattice complex version: [spinsector/helical.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/spinsector/helical.py).

**How to use it:** coordinates in units of $r_s$, spin blocks in the order of `lattice(d, order)`. `grid=4` averages over translations with a small quadrature, for cross-checks only.

**Limits:** weights for the listed densities only. This is the plain version. Later studies added amplitude terms that lower it a lot (V-094), so don't quote its energies as our best crystal.
