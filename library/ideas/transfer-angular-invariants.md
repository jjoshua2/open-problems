---
title: Test local angular products on both sides of a finite crystal crossing
state: mixed
models: HEG2D
formulas: saturated-local-moments, moment-product-trace, translation-weighted-log-step, moment-saving-forecast
code: angular-derivatives-heg, angular-fit-panels, angular-savings-grid
experiments: Q-06
experiment_log: X-heg-flex-tail
carries_to: HEG3D
carry_tried: no
added: 2026-12-28, Codex
---

**The idea**

This is a follow-up to the open polarized comparison in Q-06. The new tests are [X-heg-flex-tail](../../log/2026-12-28-X-heg-flex-tail-Codex.md).

Train the same space of smooth scalar angular moments on the fluid and crystal with distinct coefficients and equal fitting budgets. Include a nonlinear radial-only control to check whether angular structure matters. Transfer the local coefficients at fixed spacing in scaled coordinates and recenter the total log cap in proportion to particle count.

**Where it stands**

[Held-out estimates](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/data/wideScore.json) and [fresh trajectories](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/data/widePool012345.json) favor the richer angular basis at 128/31. The parameters transferred more reliably than the predictions of their savings. The [finite-cell crossing](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/grid.md) moves under both basis and size changes. Further 3D tests would need a spherical coupling and new radial backgrounds, our inference.
