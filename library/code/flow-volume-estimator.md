---
title: Positive one-probe estimate of the flow determinant and its slope
kind: kernel
origin: ours
author: jjoshua2 with AI agents
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/wave_block.py
licence: Apache-2.0
models: HEG2D
formulas: flow-volume-local-blocks
tests: identity, mean and variance formulas re-tested on random matrices on 2026-12-23; 648 stress cases in volume_stress.json; matrix-free against dense in block_results.json
experiments: E-166
added: 2026-12-23, Claude
---

**What it does:** Replaces the log determinant of each map step by local blocks, a translation term and one Gaussian probe, and gives an unbiased slope for the energy.

**How to use it:** `block_step(op, x, v, z, w)` does one step with an operator from [particle-mesh-flow](particle-mesh-flow.md). Use the same probes in every arm you compare. [wave_noise.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/wave_noise.py) gives the extra error bar for stored samples. Run from the study folder: `source env.sh`, then `bash compile.sh` (g++, numba, JAX with x64). It imports helpers from sibling study folders, so take the whole branch, not one file.

**Limits:** Tried on saved samples only. Noise reached 11 % on a cloud split in two. The conditional error bound leaves out sampling error and solver error.
