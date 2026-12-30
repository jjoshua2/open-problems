---
title: Price a charge-band direction from verifier slopes
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/pricebands.py
licence: Apache-2.0
models: HEG2D
formulas: moment-saving-forecast
tests: Compared to the 2.10.0 probe, checked all coordinate derivatives and transfer of signs to two separate banks
experiments:
experiment_log: X-heg-window21
added: 2026-12-30, Codex
---

For a polarized square, build normalized power averages in reciprocal radius bands 8, 9 and 10. Take the center minus half the sum of the neighbors. Combine the coordinate gradients before squaring. [The derivation and results](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/curvature.md#what-is-the-remaining-fourier-slope-worth) give the derivative of the log amplitude and the exact fixed-node tilt identity. The [post-hoc comparison](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/data/bandPrice.json) used separate native archives. At 21 electrons and radius 30 a strong held-out direction yielded just .001325 ± .000095 µHa/e for a .003 step. A .006 step lost energy. Transfer of the physical radii to larger cells remains untested.
