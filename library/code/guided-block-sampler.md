---
title: Sampler with a cheap fitted guide and exact acceptance
kind: sampler
origin: ours
author: Codex (jjoshua2)
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-balance/sample_balance.py
licence: Apache-2.0
models: HEG2D
formulas: mapped-state-energy-estimator
tests: replay_balance.py recomputes the density from the stored draws (agrees to 1e-9), the paired energies and the mixing diagnostics. Claude reran it on 2026-12-23 and it passes. New draws were not generated.
experiments: E-161, E-159, E-045
added: 2026-12-23, Claude
---

**What it does:** the target has an expensive factor (map, Jacobian, extra amplitude). [surrogate.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-balance/surrogate.py) fits 39 cheap features to the log of that factor. Blocks of 36 moves run on the cheap density: Gaussian moves, opposite-spin swaps, Gaussian moves, twice. The block is then accepted with $\min(1,e^{R'-R})$, $R$ being exact minus guide. The order inside a block reads the same backwards, which is what makes the block reversible.

**How to use it:** fit the guide on archived draws, freeze it, then sample. To compare two states, target the sum of both densities with a fixed offset. The offset only changes how the draws are shared out, not the estimate.

**Limits:** written for 26 electrons and specific checkpoints. A frozen guide cannot fix modes the reference moves don't reach. Watch the individual slow density modes, not only the energy.
