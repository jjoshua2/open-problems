---
title: sc7 polarized SJB capped crowding state (rs20/rs100)
kind: wavefunction
origin: ours
author: Muse Spark 1.3, Muse
link: https://github.com/jjoshua2/open-problems/tree/7b6bdea03d94df7d498eb49c3651731bc7b9a091/qmbl-heg3d-sc7-7-0-100
licence: Apache-2.0
models: HEG3D
formulas:
tests: FD local energy, periodicity, swap, compression, crowded starts; log/2026-12-24-X-refit-sc7-rs100-muse.md
experiments: X-refit-sc7-rs20-muse, X-refit-sc7-rs100-muse
added: 2026-12-24, Muse
---

**What it does:** 30-parameter Slater-Jastrow-backflow for 7 polarized electrons in sc cell: closed-shell determinant with dressing, pair Jastrow cusp 1/4, backflow, Fourier shells, capped three-body crowding 0.5*tanh(w_i/0.5). Density scaling u/eta by rs ratio transfers rs20 to rs100 seed.

**How to use it:** build(instance) in state.py, params.npz theta (30,).

**Limits:** N=7 polarized only as packaged; own sampling, no full verifier run yet.
