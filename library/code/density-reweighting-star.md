---
title: Reuse one sample at another density with exact mixed estimators
kind: analysis
origin: ours
author: jjoshua2 with AI agents
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/star_density.py
licence: Apache-2.0
models: HEG2D
formulas: zero-integral-density-reweighting, cost-ratio-density-transport
tests: rebuilt destination energies agree to 1.2e-10 (star/validation.json); divergence identity re-derived on 2026-12-23
experiments: E-169
added: 2026-12-23, Claude
---

**What it does:** Reweights stored configurations from one r_s to another at fixed nodes and map, with the noise-reducing term of [star_stein.py batch](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/star_stein.py#L4-L34), and forecasts the four cost contrasts five ways.

**How to use it:** `python star_density.py` needs the stored star arrays; `bridge(name, dest)` then `generate_stein(name, dest)`. Run from the study folder: `source env.sh`, then `bash compile.sh` (g++, numba, JAX with x64). It imports helpers from sibling study folders, so take the whole branch, not one file.

**Limits:** Fully polarized states of star13.py only. Do not use it across a factor two in r_s: the mean error on the two costs was 16 µHa per electron from 30 to 14 even with a good weight fraction.
