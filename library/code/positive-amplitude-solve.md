---
title: Small positive Ritz and log mixtures on cached angular gradients
kind: optimizer
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/ritz.py
licence: Apache-2.0
models: HEG2D
formulas: positive-amplitude-polytope, two-range-gradient-price
tests: Positive overlap, synthetic boundary optima, gradient differences and common-chain transfer at both sizes.
experiments: Q-06
experiment_log: X-heg-range-direct
added: 2026-12-29, Codex
---

[Paired cache](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/contrast.py) supplies four log factors and their full gradient Gram. [Ritz](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/ritz.py) and [log optimization](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/logmix.py) use only the cache and parent energies and weights. Never add a diagonal price twice. The log optimizer checks stationarity only in the active axes, including its one-parameter control. The two bounds differ. [Results](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/matched.md) attribute most of the new fluid gain to step size. The crystal improvement was small.
