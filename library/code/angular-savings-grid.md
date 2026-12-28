---
title: Angular transfer, paired crossing shifts and disjoint bond measurements
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/widecarry.py
licence: Apache-2.0
models: HEG2D
formulas: moment-saving-forecast, translation-weighted-log-step, structure-factors-and-size-scaling
tests: Checked all eight cells and both shifts in the initial transfer and bounded projection in Wide. Order controls passed.
experiments:
experiment_log: X-heg-flex-tail
added: 2026-12-28, Codex
---

Use the R0 and R1 polarized parent paths and bounded signed translations, retaining R2 at 64/30 separately. [carry.py](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/carry.py) verifies sources and fits before reusing results, computes kinetic and price columns and propagates the between-model covariance into the finite-cell crossing. [widecarry.py](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/widecarry.py) checks the previous gains again and measures [charge and spatial order](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/grid/order.py) using every 64th draw.

Follow the [stage sequence](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/replay.md). Every size and density uses its own Refit parent with the otherwise unchanged 128/31 angular fit. Targets reuse paths among corrections, and the roots depend on the interpolation and trial families. There is no thermodynamic phase estimate.
