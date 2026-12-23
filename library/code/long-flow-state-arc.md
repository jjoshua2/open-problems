---
title: Capped neural 26-electron state with 16 to 40 flow steps
kind: wavefunction
origin: ours
author: jjoshua2 with AI agents
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/arc_state.py
licence: Apache-2.0
models: HEG2D
formulas: flow-length-continuation, motion-amplitude-interaction-law
tests: forward against inverse map, exchange, translation, pressure (arc/*_checks.json); price formula reproduced to 2e-13 on 2026-12-23
experiments: E-072, E-074, E-075, E-076, V-063
added: 2026-12-23, Claude
---

**What it does:** The 13+13 neural state at r_s 50, 42 or 36 with a chosen number of map steps, the spectral amplitude and six pair Gaussians. [arc_metric.py law](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/arc_metric.py#L18-L29) prices a longer flow from two stored matrices.

**How to use it:** `arc_state.spec(name)` then `arc_state.build(instance, steps, tag, name)`; the README of the study shows a full example at r_s 42. Run from the study folder: `source env.sh`, then `bash compile.sh` (g++, numba, JAX with x64). It imports helpers from sibling study folders, so take the whole branch, not one file.

**Limits:** Use 16 steps: longer ones are not clearly better. Coefficients exist only for the stored lengths. 36 and 40 steps often fail the overlap gate.
