---
title: Find out whether a new feature is already in the trial
kind: optimizer
origin: ours
author: jjoshua2 with AI agents
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/adjust_metric.py
licence: Apache-2.0
models: HEG2D
formulas: one-coefficient-gaussian-charge
tests: replay_adjust.py tests a duplicate column, a change of basis and equality with the joint solve; on real data the known duplicate leaves 2.6e-10 of its norm
experiments: E-079, E-080, F-082, F-087, F-088
added: 2026-12-23, Claude
---

**What it does:** Projects proposed log-amplitude features against the old ones in the kinetic metric and reports what is left: remaining norm, energy slope with chain error, expected saving. [adjust_fit.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/adjust_fit.py) takes one bounded, noise-shrunk step.

**How to use it:** `residual(K, old, novel)` needs only the metric matrix. Drop a column whose residual norm is near zero before any solve. Follow [EQUATION_TESTS.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/EQUATION_TESTS.md) for the matched controls. Run from the study folder: `source env.sh`, then `bash compile.sh` (g++, numba, JAX with x64). It imports helpers from sibling study folders, so take the whole branch, not one file.

**Limits:** Fixed nodes only. The metric is not the energy curvature: unbounded steps from it failed the compression test. A feature can pass the screen and still give nothing on fresh samples (F-087).
