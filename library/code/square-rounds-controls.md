---
title: Double-precision rounds transfer, independent dynamics and signed kinetic checks
kind: sampler
origin: ours
author: Codex using the rounds model by Claude
link: https://github.com/jjoshua2/open-problems/blob/e66a764101315b8b5f78dae9884ed33360a52f68/research/heg-periodic-fields/window21/base21.py
licence: Apache-2.0
models: HEG2D
formulas: liquid-star-motion, kinetic-guide-distribution, reweighted-energy-identity
tests: Signed finite differences, JAX logarithmic and directional AD, Ewald with two splittings, reversibility and qualified research pairs
experiments:
experiment_log: X-heg-window21
added: 2026-12-29, Codex
---

Start with [the recipe](https://github.com/jjoshua2/open-problems/blob/e66a764101315b8b5f78dae9884ed33360a52f68/research/heg-periodic-fields/window21/replay.md) and fixed inputs. The CPU engine uses double precision without fast math. The [state](https://github.com/jjoshua2/open-problems/blob/feb32fbdaeeee386b8d81034cb35e77aefdba446/qmbl-gas-rounds/state.py) takes positions in bohr. Native banks use scaled coordinates. The native samplers use reversible tapered kicks, an exact Metropolis test and a plain Gaussian step.

[Signed derivatives](https://github.com/jjoshua2/open-problems/blob/e66a764101315b8b5f78dae9884ed33360a52f68/research/heg-periodic-fields/window21/signed21.py) avoid the final subtraction in the logarithmic Hessian formula. Preserve failed near-node tests too. [Stability checks](https://github.com/jjoshua2/open-problems/blob/e66a764101315b8b5f78dae9884ed33360a52f68/research/heg-periodic-fields/window21/tail21.py) follow the nearest pair while holding its center fixed. The [comparison with the unchanged entry](https://github.com/jjoshua2/open-problems/blob/e66a764101315b8b5f78dae9884ed33360a52f68/research/heg-periodic-fields/window21/data/pair38/summary.json) and [rounds result](https://github.com/jjoshua2/open-problems/blob/e66a764101315b8b5f78dae9884ed33360a52f68/research/heg-periodic-fields/window21/data/pairrounds/summary.json) are both research pairs.
