---
title: Flow displacement and its derivative products on a mesh
kind: kernel
origin: ours
author: jjoshua2 with AI agents
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/wave_flow.py
licence: Apache-2.0
models: HEG2D
formulas: flow-volume-local-blocks, gaussian-wavelength-profile, collective-oscillator-costs
tests: dense comparison in flow_results.json and mesh_results.json (displacement below 2e-15, Jacobian products below 2e-13, long-wave sum below 3e-13); not rerun here
experiments: E-166
added: 2026-12-23, Claude
---

**What it does:** Computes the six-Gaussian displacement, Jacobian-vector products, the 2 by 2 same-particle blocks, the inverse map and carried gradients without storing the Jacobian. [wave_mesh.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/wave_mesh.py) does the same for the long-wave correction.

**How to use it:** `Flow(n).evaluate(x, blocks=True)` returns the displacement, a product function and the blocks. Positions are fractions of the box. Defaults: mesh step .12 and window .32 in units of r_s. Run from the study folder: `source env.sh`, then `bash compile.sh` (g++, numba, JAX with x64). It imports helpers from sibling study folders, so take the whole branch, not one file.

**Limits:** NumPy and FFT on one configuration at a time, square cells only. No timing gain has been shown at the sizes tested (37 to 50).
