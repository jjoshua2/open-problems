---
title: Matched Flex amplitude fits and three independent sampling methods
kind: sampler
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/widerun.py
licence: Apache-2.0
models: HEG2D
formulas: saturated-local-moments, translation-weighted-log-step, moment-product-trace
tests: Six 128/31 panels with paired increments, signed endpoint and finite-step tests. Split warnings retained.
experiments:
experiment_log: X-heg-flex-tail
added: 2026-12-28, Codex
---

On branch codex/heg-flex-tail, use [the replay](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/replay.md) from a disposable export. The [optimizer](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/train.py) uses an earlier independent gradient metric, two separate force estimates, normalized damping and a bounded change to log amplitude. [Wide](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/wide.md) trains nested polynomial sets. Fresh HMC and Langevin accept against the full log amplitude. The proposals may use cheaper parent gradients. A separate guided HMC run changes the target with known anchor probabilities.

See [local checks](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/data/wideActual.json) and [repeated energies and warnings](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/data/widePool012345.json). This is a custom-cell research experiment. The scalar changes preserve inherited spatial nodes. Equilibration, signed cancellations and the tail of the empirical kinetic residual need independent checks.
