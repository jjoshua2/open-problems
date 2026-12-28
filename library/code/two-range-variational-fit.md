---
title: A second angular fit with a shorter cutoff and a scalar control
kind: optimizer
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/f9ff832780f99b90f8ad8f649908d3064bf6adbd/research/heg-periodic-fields/flex24/innerfit.py
licence: Apache-2.0
models: HEG2D
formulas: two-range-gradient-price, moment-product-trace, translation-weighted-log-step
tests: Independent kinetic metric and force paths, signed jackknife tests on a second 128/31 triplet and transfer to 32 on earlier paths.
experiments:
experiment_log: X-heg-flex-tail
added: 2026-12-28, Codex
---

Use [the frozen plan](https://github.com/jjoshua2/open-problems/blob/f9ff832780f99b90f8ad8f649908d3064bf6adbd/research/heg-periodic-fields/flex24/inner.md) on codex/heg-flex-tail. The solver uses one metric with normalized damping, two estimated gradients and an off-diagonal signal. This time the features measure the angular environment on a shorter length. Keep the original exponent and add a new one. Rescaling the old exponent provides a separate control.

[Held-out measurement](https://github.com/jjoshua2/open-problems/blob/f9ff832780f99b90f8ad8f649908d3064bf6adbd/research/heg-periodic-fields/flex24/innerscore.py) uses actual local energies of the Wide trial. [Earlier-law measurement](https://github.com/jjoshua2/open-problems/blob/f9ff832780f99b90f8ad8f649908d3064bf6adbd/research/heg-periodic-fields/flex24/innergrid.py) uses actual local energies of Refit with both corrections evaluated from scratch. Their derivative calculations use different ways of changing the radial length. [Fluid](https://github.com/jjoshua2/open-problems/blob/f9ff832780f99b90f8ad8f649908d3064bf6adbd/research/heg-periodic-fields/flex24/data/innerG.json) and [crystal](https://github.com/jjoshua2/open-problems/blob/f9ff832780f99b90f8ad8f649908d3064bf6adbd/research/heg-periodic-fields/flex24/data/innerC.json) store coefficients, diagnostics and training provenance. The fitted global bounds depend on system size. The two laws must have adequate weight overlap. Additional sampling is required to check absolute energies of these new candidates.
