---
title: Refit Fourier density response after bounded angular corrections
kind: optimizer
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/fit.py
licence: Apache-2.0
models: HEG2D
formulas: pair-projected-gain, off-diagonal-force-products, reweighted-energy-identity, endpoint-kinetic-split, tilted-density-triangles
tests: Separate forces and metric. Signed held-out screens and two fresh batches at N128 rs33, 25 maximum-influence rows checked using finite differences and full signed endpoint derivatives. Compact replay corrected and repeated.
experiments: Q-06
experiment_log: X-heg-response33
added: 2027-01-01, Codex
---

The [fit](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/fit.py) uses the final dressed state and conditional translation weights at both twists. The proposed bounded update has no independent spin labels. [Screen](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/screen.py) checks its full gradient cost on independent trajectories and [direct simulation](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/live.py) preserves the undressed guide. Keep distinct streams for both fitting forces, metric, validation and confirmation.

[Run and replay](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/replay.md). Use [parts.py](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/parts.py) for a descriptive split into contributions along and outside linear pair directions. Use [signed_response.py](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/signed_response.py) to check endpoint signs, gradients, traces and the kinetic cross term. The scripts assume the specified HEG layout. Fit new coefficients before relying on transfer. [Experiment log](../../log/2027-01-01-X-heg-response33-Codex.md)
