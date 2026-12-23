---
title: Capped Slater-Jastrow-backflow base with the bounded outer layer
kind: wavefunction
origin: ours
author: Codex (jjoshua2), base from patunz/qmbl-heg2d
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-hierarchy/state_capped.py
licence: Apache-2.0
models: HEG2D
formulas: capped-displacement-square, spectral-motion-amplitude, pair-cusp-with-backflow, three-body-square-signs
tests: check_state.py (forward values, exchange, translation, gradients) and check_units.py (local energy with a full Hessian), described in HEG2D-hierarchy/RESPONSE.md. Claude, 2026-12-23: loaded with three stored checkpoints, unlike-spin cusp exact, like-spin cusp not (see the cusp formula).
experiments: E-049, V-052, E-052, E-089, E-090, V-053
added: 2026-12-23, Claude
---

**What it does:** `state_capped.py` is the extended Slater-Jastrow-backflow state (eight charge and spin shells, squared displacement) with a smooth cap on that square, and a neural-Jastrow version. [state_response.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-hierarchy/state_response.py) adds one unit of motion with the spectral amplitude on top. [state_capped26.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-hierarchy/state_capped26.py) does the cap for the older 26-electron checkpoints, which use fractional coordinates.

**How to use it:** `build(instance)` or `build_neural(instance)`, JAX x64. It accepts a plain patunz checkpoint: missing spin shells and the missing square are padded with zeros.

**Limits:** square cell, zero twist, closed shells. The spectral layer does a dense solve in $2N$ dimensions, so its cost grows as $N^3$ per evaluation and more for the Laplacian. Like-spin contacts have a small wrong slope.
