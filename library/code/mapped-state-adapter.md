---
title: JAX adapter that moves a whole wavefunction by an invertible map
kind: wavefunction
origin: ours
author: Codex (jjoshua2)
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-transfer/state_transfer.py
licence: Apache-2.0
models: HEG2D
formulas: effective-time-density-scaling, gaussian-density-field, imaginary-time-displacement-amplitude, mapped-state-energy-estimator
tests: verify.py in the same folder: inverse map, log amplitude and gradient against the forward calculation, like-spin exchange, translation and wrapping on four cells, and a finite-difference local energy on one 74-electron point. Results stored in data/verify_*.json. Not rerun here.
experiments: V-048, E-044, E-045, E-048
added: 2026-12-23, Claude
---

**What it does:** wraps any state $\Psi_0$ as $\Psi(y)=\Psi_0(x)e^{A(x)}$, $y=T(x)$, eight steps of a six-width Gaussian field. The verifier hands in $y$, so the adapter solves for $x$ by fixed-point iteration and supplies the derivative of the inverse by hand (`custom_jvp`), which keeps the Laplacian exact without differentiating the loop.

**How to use it:** `build(instance)` or `build_neural(instance)`, then call with parameters and positions in bohr, spin up first. Needs JAX with x64. `wrap(instance, base)` takes any base with the same calling convention.

The same pattern with the Coulomb amplitude for 26 electrons is in [laws/coulomb4_5](https://github.com/jjoshua2/open-problems/tree/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-laws/laws/coulomb4_5) and [laws/coulomb4_8](https://github.com/jjoshua2/open-problems/tree/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-laws/laws/coulomb4_8). Each checkpoint must be used with the `state.py` in its own folder. With another adapter the same file silently evaluates a different state.

**Limits:** 21 to 74 electrons, square cell, zero twist. The map must be a contraction at each step, otherwise the inverse returns NaN. The bases next to it (`state_ext_lean.py`, `state_ext_nj.py`) have the uncapped displacement term: use [the capped ones](spectral-capped-adapter.md).
