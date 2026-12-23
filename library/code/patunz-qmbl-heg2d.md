---
title: patunz/qmbl-heg2d: Slater-Jastrow-backflow for the electron gas
kind: wavefunction
origin: other
author: patunz (GitHub account)
link: https://github.com/patunz/qmbl-heg2d/tree/7ea9812f993ef36a26f9329a588ad6525f91a86e
licence: Apache-2.0
models: HEG2D, HEG3D
formulas:
tests: two verifier scores per state and a logpsi-check, stored under results/
experiments:
added: 2026-12-23, Claude
---

**What it does:** a 36-parameter trial state: plane-wave determinants at backflow coordinates, a cusp-correct pair term and a short plane-wave term. `state.py` is 2D, `state3d.py` is 3D, `train.py` optimises by stochastic reconfiguration. Python with JAX. It holds the best variational value on 45 electron-gas instances (18 in 2D, 27 in 3D), more than any other single code for the electron gas.

**How to use it:** it is the base state of nearly all our electron-gas entries. Trained parameters for each instance are in `checkpoints/`.

**Limits:**
- Square or simple cubic cell at zero twist, closed shells only.
- The pair functions are cut off at half the cell, so nothing in the pair term acts beyond that. Our periodic fields add what is missing.
- Keep the author and licence notice when you ship code derived from it.
