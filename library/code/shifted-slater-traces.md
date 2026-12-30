---
title: Forward derivatives through a shifted polarized Slater matrix
kind: evaluator
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/8bdda9f3a54915ee26f26f9eafd639a65537615a/research/heg-periodic-fields/window21/pole21.py
licence: Apache-2.0
models: HEG2D
formulas: shifted-slater-compound
tests: Explicit permutation derivatives at exact and nearby singularities, two SVD shifts, packaged pilot and artificial clusters
experiments:
experiment_log: X-heg-window21
added: 2026-12-29, Codex
---

The [derivation](https://github.com/jjoshua2/open-problems/blob/8bdda9f3a54915ee26f26f9eafd639a65537615a/research/heg-periodic-fields/window21/pole.md) treats the second-order row correction in the existing rounds model. A pinned source prefix supplies the same features. The code replaces the contraction for diagnosis and runs two forward directional derivatives of the signed normalized amplitude per coordinate. Record both the absolute error of the kinetic numerator and the error after dividing by the measured amplitude. Compare both shifts. A small shift spread alone cannot detect rounding shared by the feature calculations. [The clustered stress test](https://github.com/jjoshua2/open-problems/blob/8bdda9f3a54915ee26f26f9eafd639a65537615a/research/heg-periodic-fields/window21/verification.md) found such ill-conditioned cases.
