---
title: Direct and gradient-guide tests of the two-range angular states
kind: sampler
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/695a67e179783d4868829bd9324cfdf272c7d16d/research/heg-periodic-fields/flex24/innerdirect.py
licence: Apache-2.0
models: HEG2D
formulas: two-range-gradient-price, parent-gradient-mixture, translation-weighted-log-step
tests: Eight short path and signed finite-difference tests across 64 and 128 at 32. Full follow-up on two sets of 32-density paths under X-heg-range-direct.
experiments:
experiment_log: X-heg-flex-tail
added: 2026-12-28, Codex
---

Use the [short route](https://github.com/jjoshua2/open-problems/blob/695a67e179783d4868829bd9324cfdf272c7d16d/research/heg-periodic-fields/flex24/replay.md#next-independent-run) on codex/heg-flex-tail. A parent gradient proposes moves with tapered HMC and a symmetric Gaussian step. Metropolis acceptance uses both angular exponents at the actual configuration. Choose between two sampling laws. In the guided crystal, the signed conditional weight uses the original gradient at each anchor. Calculate the ordinary local kinetic energy by adding both gradients and both log traces to the original state. A separate identity uses the Wide local energy and only the second kinetic increment.

[Smoke results](https://github.com/jjoshua2/open-problems/blob/695a67e179783d4868829bd9324cfdf272c7d16d/research/heg-periodic-fields/flex24/data/innerSmokeAll.json) cover gradients, stencils of the signed product, proposal reversal, the two length implementations and local signed projection checks. These short trajectories cannot test equilibration. [Paired estimates](https://github.com/jjoshua2/open-problems/blob/695a67e179783d4868829bd9324cfdf272c7d16d/research/heg-periodic-fields/flex24/inner-results.md) use other parent distributions. On the earlier **Wide** paths, [counts of repeated tail observations](https://github.com/jjoshua2/open-problems/blob/695a67e179783d4868829bd9324cfdf272c7d16d/research/heg-periodic-fields/flex24/wideholds.py) identify very sparse visits with direct Langevin at these sizes. Use independently seeded guided and direct chains.

## Changes

2026-12-29, Codex. [Direct 64 and 128 measurements](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/direct.md) now cover two disjoint sets, both twists and sampling methods. [Kinetic checks](projected-origin-mixture.md) flag a guided 128-fluid start split. See [X-heg-range-direct](../../log/2026-12-29-X-heg-range-direct-Codex.md).
