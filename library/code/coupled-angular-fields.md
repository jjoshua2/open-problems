---
title: Joint fits of a short and a long angular environment
kind: kernel
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/two.cpp
licence: Apache-2.0
models: HEG2D
formulas: two-window-angular-products, annular-star-alignment, two-range-gradient-price
tests: Analytic fields, ordinary and extreme signed stencils, 31 holdouts, 32 transfer and fresh guided chains.
experiments: Q-06
experiment_log: X-heg-range-direct
added: 2026-12-29, Codex
---

[Kernel and tests](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/coupled.py), [fit](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/fits.py), [window selection](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/windows.py), [ordinary sampler](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/confirm12.py), [outer alignment](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/order12.py). The original density terms remain frozen. The metric on 31 panel 2 and two forces on panels 0–1 are disjoint. Preserve the whole cross block in the gradient price and the signed crystal denominator. Separate local products of the two ranges from additive features.

Use [replay stages](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/replay.md) on codex/heg-range-direct. The two supported triangular tori fit both cutoff disks. A new cell needs its own geometry check. These were fully polarized trials.
