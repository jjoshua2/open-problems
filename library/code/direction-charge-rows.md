---
title: Evaluate density products and their directional derivative without a full gradient tensor
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/84932ce6186c2fb2bcf202e409e5907cbb2b189e/research/heg-periodic-fields/map64/direction.cpp
licence: Apache-2.0
models: HEG2D
formulas: shape-field-transport, projected-shape-triangles
tests: 2304 metric points, directional derivative and scalar values within 9e-16 absolute of full basis. Four direct batches and 53 signed stencil checks.
experiments: Q-06
experiment_log: X-heg-shapetransfer64
added: 2027-01-01, Codex
---

For each positive Fourier mode compute the charge sum and its directional derivative $i\sum_j(q\cdot u_j)e^{iqx_j}$. Fill opposite modes by conjugation. The product rule computes pair and triangle directional derivatives with two rows per basis. Use $u=\nabla F$ when differentiating the kinetic price on a bank tilted by a previous field $F$. See [targetfit.py](https://github.com/jjoshua2/open-problems/blob/84932ce6186c2fb2bcf202e409e5907cbb2b189e/research/heg-periodic-fields/map64/targetfit.py) for array order, gradient tests and use in the covariance force. Requires the closed, nonzero two-dimensional Fourier grid and the explicit index bounds in Values.
