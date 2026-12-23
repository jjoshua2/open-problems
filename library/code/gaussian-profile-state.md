---
title: JAX state with the neutral Gaussian long-wave profile
kind: wavefunction
origin: ours
author: jjoshua2 with AI agents
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/wave_state.py
licence: Apache-2.0
models: HEG2D
formulas: gaussian-wavelength-profile, charge-transfer-across-size
tests: forward and inverse evaluation, exchange, translation and compression checks stored in wave_results; formulas re-verified by quadrature on 2026-12-23
experiments: E-067, E-071, E-086
added: 2026-12-23, Claude
---

**What it does:** The transferred state plus reciprocal amplitude, quarter-spacing radial term, softer core and the wavelength profile, for 45 polarized and 50 balanced electrons at r_s 22 and 37 polarized at r_s 10.

**How to use it:** `instance, params = wave_state.generate("test45p")`, `apply = wave_state.build(instance)`, then `apply(params, x)` with positions in bohr, shape (batch, 2N), up spins first. Returns sign and log. The separate driver [wave_eight.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/wave_eight.py) does 29 electrons at r_s 8. Run from the study folder: `source env.sh`, then `bash compile.sh` (g++, numba, JAX with x64). It imports helpers from sibling study folders, so take the whole branch, not one file.

**Limits:** Refuses any other cell on purpose. Not entered on the leaderboard. The JAX side builds a dense Jacobian, so cost grows as the cube of N.
