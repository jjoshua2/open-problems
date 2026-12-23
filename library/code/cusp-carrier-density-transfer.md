---
title: Generate a Slater-Jastrow-backflow checkpoint at another density
kind: wavefunction
origin: ours
author: Codex (jjoshua2)
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-tangent/kernel35.py
licence: Apache-2.0
models: HEG2D
formulas: jastrow-density-transfer, rpa-jastrow-density-derivative, effective-time-density-scaling
tests: polynomial checked in exact fractions on import. Claude, 2026-12-23: degree.py's general formula rerun for dimensions 1 to 3 and degrees 0 to 10, passes.
experiments: E-055, E-056, F-064, E-165
added: 2026-12-23, Claude
---

**What it does:** turns the fitted parameters of an anchor at $r_s=15$ into ordinary checkpoint coefficients at the target density, with the right pair-Jastrow slope and the backflow unchanged in box units. No optimization at the target.

**How to use it:** `build_model('26_P_13_13_30')` returns the parameter dictionary for [the capped adapter](spectral-capped-adapter.md) or patunz's `state.py`. The anchor file `models/<cell>_15/params.npz` must exist. For another anchor density, change `anchor()` and the 15 inside `delta()`.

**Limits:** same electron number and spin. The scripts import each other across HEG2D-mixed, HEG2D-hierarchy and HEG2D-repair, so source `env.sh` first.
