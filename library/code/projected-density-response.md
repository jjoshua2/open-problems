---
title: Projected HEG density optimization and guided confirmation at 128/31
kind: optimizer
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/README.md
licence: Apache-2.0
models: HEG2D
formulas: linear-density-smoothing, off-diagonal-force-products, paired-projection-normalization, stratified-signed-chain-errors, bounded-translation-anchors, kinetic-guide-distribution, averaging-density-iterates
tests: Periodic quadrature, signed chain reduction, historical holdouts and independent sampling at final twists 10 and 11.
experiments:
experiment_log: X-heg-guide31
added: 2026-12-26, Codex
---

[Sampling](https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/replay.sh) calls the kinetic guide on the polarized fluid and two translation estimators on fresh crystal coordinates. [Analysis](https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/report31.py) keeps the twist and replicate weights fixed. [The transfer test](https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/transfer.py) changes only the Fourier log amplitude. [The values kernel](https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/values.cpp) uses conjugate Fourier partners to evaluate all feature values without derivative matrices. [The optimizer](https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/crossfit.py) computes projected forces on the original WXY banks with a separate T metric. [Checks](https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/crosscheck.py) use paired signed ratios for smooth changes. The [model check](https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/check_models.py) uses a separate product rule for the log-amplitude differences. These gains have different uncertainties from absolute variational energies. No determinant changes are scored by these ratios.

[Research log](../../log/2026-12-26-X-heg-guide31-Codex.md) · [Derivations](https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/method.md)
