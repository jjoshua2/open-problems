---
title: Crystal energies on finite cells: Madelung, phonons, cubic and quartic terms
kind: analysis
origin: ours
author: ChatGPT Codex
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/origins/phonons.py
licence: Apache-2.0
models: HEG2D, HEG3D
formulas: crystal-energy-expansion
tests: all coefficients reproduced for triangular 9 and 16 and BCC 16 by an independent program with automatic derivatives, 8 digits (Claude 2026-12-23); its own Cartesian cross-check
experiments: E-120, V-081, F-122
added: 2026-12-23, Claude
---

**What it does:** `resolve(d, m)` builds the $m^d$ triangular or $2m^3$ BCC cell, sums second to fourth derivatives of the periodic Coulomb interaction, and returns zero point energy and the $r_s^{-2}$ coefficients. Momentum conservation reduces the cubic term to $O(N^2)$ pairs. BCC harmonic only: [stiffness/crystal.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/stiffness/crystal.py). Filters that replace the three-phonon denominator: [lattice/filters.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lattice/filters.py).

**How to use it:** NumPy and SciPy only. Cells up to 64 electrons take seconds. Stored results for 15 cells are in [origins/data/phonons.json](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/origins/data/phonons.json).

**Limits:** labeled electrons, no exchange. Only equal-sided cells.
