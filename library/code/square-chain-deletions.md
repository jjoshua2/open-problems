---
title: Rebuild signed and raw bridge differences from sufficient statistics
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/8bdda9f3a54915ee26f26f9eafd639a65537615a/research/heg-periodic-fields/window21/starts21.py
licence: Apache-2.0
models: HEG2D
formulas: cross-mass-guided-normalization, angle-energy-partition
tests: Reproduces saved bridge values, chain errors and start splits without the position banks
experiments:
experiment_log: X-heg-window21
added: 2026-12-29, Codex
---

Recomputes unadjusted separate-chain differences first, then raw bridge, signed estimate and cross correction. Deletes each chain in the uniform and perturbed grid subsamples separately. The [common-bank reduction](https://github.com/jjoshua2/open-problems/blob/8bdda9f3a54915ee26f26f9eafd639a65537615a/research/heg-periodic-fields/window21/reduce21.py) also handles comparisons sharing one parent, with one deletion per unique bank and chain across all affected terms. Energy and influence tails must be inspected separately. A large ESS for the weights can coexist with large single-row variance contributions.

Use the [independent receipt audit](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/audit21.py) for absolute energies. It checks all twelve archived sampler cards and both later crowd diagnostics using only the Python standard library. The diagnostic and sampling budgets differ.
