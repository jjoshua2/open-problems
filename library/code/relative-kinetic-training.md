---
title: Pair-relative kinetic regularization for the short radial splines
kind: optimizer
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/8bdda9f3a54915ee26f26f9eafd639a65537615a/research/heg-periodic-fields/window21/pairwall.py
licence: Apache-2.0
models: HEG2D
formulas: relative-kinetic-tangent
tests: Zero-weight parity, center conservation and signs of the quadratic terms, toy and real derivative tests, two held-out sampling laws
experiments:
experiment_log: X-heg-window21
added: 2026-12-29, Codex
---

[Matched fits](https://github.com/jjoshua2/open-problems/blob/8bdda9f3a54915ee26f26f9eafd639a65537615a/research/heg-periodic-fields/window21/curvature21.py) add a training-only penalty to a scratch copy of the 21-electron liquid trainer. Use $h=.004$, 64 examples per iteration and linearized residuals from the most recent five sets. The penalty is .25 µHa/e at 250 µHa/e RMS before robust weighting. The frozen extended model gained [.287 ± .007 µHa/e](https://github.com/jjoshua2/open-problems/blob/8bdda9f3a54915ee26f26f9eafd639a65537615a/research/heg-periodic-fields/window21/data/audit-curvature.json) by the signed estimator relative to the four-shell model, raw bridge .250 ± .047. One direct point strongly affected the variance. The original-range refit failed a kinetic threshold, leaving the causal contribution of the penalty unresolved.
