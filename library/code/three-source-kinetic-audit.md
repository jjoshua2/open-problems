---
title: Mixed HMC and Langevin tests of nodal tails and signed energies
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/f9ff832780f99b90f8ad8f649908d3064bf6adbd/research/heg-periodic-fields/flex24/widebalance.py
licence: Apache-2.0
models: HEG2D
formulas: parent-gradient-mixture, kinetic-normalization-bridge
tests: Two-site derivative, chain and block checks, weighted stencils on signed endpoints and independent ratio reductions for 48 jobs.
experiments:
experiment_log: X-heg-flex-tail
added: 2026-12-28, Codex
---

On codex/heg-flex-tail [the analysis](https://github.com/jjoshua2/open-problems/blob/f9ff832780f99b90f8ad8f649908d3064bf6adbd/research/heg-periodic-fields/flex24/fresh-diagnostics.md) combines direct HMC, guided HMC and direct Langevin with a fresh root on every twist and repetition. The shared guide uses the old gradient. Check kinetic balance with the new one. The tilted law test gives each sampler a bounded relative weight near a regular simple node.

[Archive-only verification](https://github.com/jjoshua2/open-problems/blob/f9ff832780f99b90f8ad8f649908d3064bf6adbd/research/heg-periodic-fields/flex24/finalcheck.py) recomputes delete-chain ratios and cross-checks fit, source and path identities. With full paths available, [the endpoint test](https://github.com/jjoshua2/open-problems/blob/f9ff832780f99b90f8ad8f649908d3064bf6adbd/research/heg-periodic-fields/flex24/extreme.py) differentiates the unnormalized signed numerator through zeros. [The order check](https://github.com/jjoshua2/open-problems/blob/f9ff832780f99b90f8ad8f649908d3064bf6adbd/research/heg-periodic-fields/flex24/onpath.py) uses thinning only for the costlier observables. See [the 32 results](https://github.com/jjoshua2/open-problems/blob/f9ff832780f99b90f8ad8f649908d3064bf6adbd/research/heg-periodic-fields/flex24/at32-results.md). These tests cannot certify full mixing.
