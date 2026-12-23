---
title: One-number spin refit that keeps the cusp
kind: kernel
origin: ours
author: ChatGPT Codex
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/stiffness/spin_patch.py
licence: Apache-2.0
models: HEG2D
formulas: cusp-free-spin-direction, bounded-log-gates
tests: slope and curvature formula on a toy, cusp constraint of the stored weights (Claude 2026-12-23); forward, reverse and direct energies in V-015
experiments: V-015, F-021, E-019, E-018
added: 2026-12-23, Claude
---

**What it does:** `patch(params, rs, t)` shifts the stored Jastrow polynomial, so the state costs nothing extra. `feature` evaluates the direction, `refit` returns the best single step from training samples, `tilt` scores it on others.

**How to use it:** fit `t` on your own parent. For a parent evaluated by integration by parts pass `cross`. Forecast without target data, plain 2D parents only: [origins/transfer.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/origins/transfer.py).

**Limits:** balanced 2D squares with the original cutoff ratio 4.5189. In a state with coordinate maps, `patch` acts inside the map. To act on physical positions add `t*feature` outside.
