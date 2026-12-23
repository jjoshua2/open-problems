---
title: 26-electron state at rs = 50 with five nested coordinate maps
kind: wavefunction
origin: ours
author: ChatGPT Codex
link: https://github.com/jjoshua2/open-problems/blob/695663ab62c9a365d1d2ce87763f6b083950389c/research/heg2d-rs50/neural/HEG2D-laws/laws/coulomb4_8/state.py
licence: Apache-2.0
models: HEG2D
formulas: spin-wave-map-and-displaced-contact, neural-density-jastrow, imaginary-time-displacement-amplitude
tests: official logpsi-check on 24 configurations, largest difference 4e-9 (PR 15); wrap, exchange, translation, position of the contact kink and a small compression rerun (Claude 2026-12-23)
experiments: V-023, V-024, E-044, E-045, F-048
added: 2026-12-23, Claude
---

**What it does:** the entry [#15](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15) in one file: a neural 26-electron state inside a spin wave map, a charge-triangle flow, a Gaussian map, a compact map and the Coulomb-action map. The [folder](https://github.com/jjoshua2/open-problems/tree/695663ab62c9a365d1d2ce87763f6b083950389c/research/heg2d-rs50/neural/HEG2D-laws/laws/coulomb4_8) holds two checkpoints.

**How to use it:** `build(instance)`. The maps are separate functions with their own inverse and derivative rule (`push`, `pull` pairs), which makes them easy to lift out.

**Limits:** the innermost spin map moves the unlike-spin contact by about 0.5 bohr, fine at $r_s=50$ and not at high density. The displacement term inside is uncapped. The fixed inner iterations set the precision to about $10^{-9}$, so finite differences of the energy below that mean nothing.
