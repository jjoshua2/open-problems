---
title: Density change on signed translated electron-gas paths
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/19d9902a6ee1e6742bf61385e89b2b08ddaf0cf4/research/heg-periodic-fields/dilation33/dilate.py
licence: Apache-2.0
models: HEG2D
formulas: signed-kinetic-density-change, frozen-density-dilation, parent-gradient-mixture, two-range-gradient-price
tests: Signed three-translation quadrature to 4.5e-13, sign-loss counterexample, eight exact-bank reconciliations at 64 and 128, swapped and identical trials, large log offsets and point-mass derivatives.
experiments: Q-06
experiment_log: X-heg-dilation33
added: 2026-12-30, Codex
---

[Replay](https://github.com/jjoshua2/open-problems/blob/19d9902a6ee1e6742bf61385e89b2b08ddaf0cf4/research/heg-periodic-fields/dilation33/README.md) for X-heg-dilation33. The [driver](https://github.com/jjoshua2/open-problems/blob/19d9902a6ee1e6742bf61385e89b2b08ddaf0cf4/research/heg-periodic-fields/dilation33/run.sh) builds the pinned double evaluators. Use the 32 Selected banks and the first guided Carry bank at 33. Hashes, chain IDs, proposal parameters, scaled energies and anchor weights must agree. Replaying a bank counts once. [Discrete test](https://github.com/jjoshua2/open-problems/blob/19d9902a6ee1e6742bf61385e89b2b08ddaf0cf4/research/heg-periodic-fields/dilation33/discrete.py) needs no trajectories.

Use [Trial](https://github.com/jjoshua2/open-problems/blob/19d9902a6ee1e6742bf61385e89b2b08ddaf0cf4/research/heg-periodic-fields/dilation33/trial33.py) to select the radius-specific parent without changing the density prefactor on an older object. It keeps the 128/31 coefficients and N-dependent offsets fixed, then optionally adds a bounded two-range field from the [split fit](https://github.com/jjoshua2/open-problems/blob/19d9902a6ee1e6742bf61385e89b2b08ddaf0cf4/research/heg-periodic-fields/dilation33/fit.py). [Direct sampler](https://github.com/jjoshua2/open-problems/blob/19d9902a6ee1e6742bf61385e89b2b08ddaf0cf4/research/heg-periodic-fields/dilation33/sample.py) records warm-up order, split R-hat, influence and kinetic balance. [Point tests](https://github.com/jjoshua2/open-problems/blob/19d9902a6ee1e6742bf61385e89b2b08ddaf0cf4/research/heg-periodic-fields/dilation33/tails.py) check both signed endpoints. [Guide diagnostic](https://github.com/jjoshua2/open-problems/blob/19d9902a6ee1e6742bf61385e89b2b08ddaf0cf4/research/heg-periodic-fields/dilation33/balance33.py) uses equal source masses on the first ordinary and first guided repetitions. Keep the direct kinetic tails and the failed coarse-step checks. No evidence here on spin-balanced states or open leaderboard cells.
