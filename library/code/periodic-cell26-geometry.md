---
title: Square and triangular cell kernels for 26 (and odd polarized) electrons
kind: sampler
origin: ours
author: jjoshua2 with AI agents
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/cell26.py
licence: Apache-2.0
models: HEG2D
formulas: periodic-angular-moments, one-coefficient-gaussian-charge, ideal-shell-structure-factor
tests: sampler against an independent JAX state, images, rotation, exchange, two Ewald widths (cell_check.py and cell/inverse.json); uniform moments recomputed on 2026-12-23
experiments: E-077, F-080, F-081, V-064, E-078, F-086
added: 2026-12-23, Claude
---

**What it does:** One code for both cell shapes: smooth periodic distance and vector from the shortest reciprocal star, nearest-image search that is right for the oblique cell, a numba Metropolis sampler for the capped neural 26-electron state. [star13.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/star13.py) does fully polarized cells of 9 to 31 electrons with images beyond the half box.

**How to use it:** `cell_state.build(tri=True, r=42, m=24, key="fit")` in [cell_state.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/cell_state.py) for the state, `cell26.sample(...)` to draw. Run from the study folder: `source env.sh`, then `bash compile.sh` (g++, numba, JAX with x64). It imports helpers from sibling study folders, so take the whole branch, not one file.

**Limits:** cell26.py fixes 13 up and 13 down. Rounding each coordinate to find the nearest image is wrong on the triangle: copy the adjacent-row test instead.
