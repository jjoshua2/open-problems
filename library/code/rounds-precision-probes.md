---
title: Compare HEG native builds and packaged derivatives on common rows
kind: diagnostic
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/8bdda9f3a54915ee26f26f9eafd639a65537615a/research/heg-periodic-fields/window21/precision21.py
licence: Apache-2.0
models: HEG2D
formulas: shifted-slater-compound
tests: Six checkpoints, 64 identical inputs each in two native builds and JAX, crowded starts and separate extreme direct rows
experiments:
experiment_log: X-heg-window21
added: 2026-12-29, Codex
---

[Launcher](https://github.com/jjoshua2/open-problems/blob/8bdda9f3a54915ee26f26f9eafd639a65537615a/research/heg-periodic-fields/window21/precision.sh) uses float64 without fast math. Check relative log amplitudes, phases and drifts before comparing second derivatives, and keep direct and artificial inputs separate. [Unfiltered starts](https://github.com/jjoshua2/open-problems/blob/8bdda9f3a54915ee26f26f9eafd639a65537615a/research/heg-periodic-fields/window21/crowd21.py) use one global move and three single-electron moves per sweep. [Extreme-point replay](https://github.com/jjoshua2/open-problems/blob/8bdda9f3a54915ee26f26f9eafd639a65537615a/research/heg-periodic-fields/window21/extremes21.py) uses the largest 32 energy deviations, largest 16 squared gradients and the closest 16 pairs. Do not substitute a guided or reweighted energy series in [the tail order statistic](https://github.com/jjoshua2/open-problems/blob/8bdda9f3a54915ee26f26f9eafd639a65537615a/research/heg-periodic-fields/window21/direct_tails.py).
