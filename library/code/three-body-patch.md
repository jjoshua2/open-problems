---
title: Three-body field as a drop-in factor, with a no-fit starting point
kind: wavefunction
origin: ours
author: ChatGPT Codex
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/exchange/patch.py
licence: Apache-2.0
models: HEG2D, HEG3D
formulas: distinct-neighbor-field, projected-three-body-start, bounded-log-gates
tests: wrap, translation, exchange sign at 74 and 114 electrons and the stored rule coefficients (Claude 2026-12-23); 200 one-electron updates to 3e-14 in exchange/data; PRs #146 and #147 report independent JAX parity
experiments: V-093, V-012, F-016, E-156
added: 2026-12-23, Claude
---

**What it does:** `log_patch(xp, x, p)` returns the extra log amplitude at the original electron positions. `frozen(d, n, rs)` gives parameters for any balanced fluid without samples from it. `make_square("softbare114_30")` is a full 114-electron state (also `softbare74_30`). [exchange/increment.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/exchange/increment.py) does one-electron updates in linear time.

**How to use it:** copy `patch.py` and [exchange/portable.json](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/exchange/portable.json) together. `log_patch` takes coordinates in units of $r_s$, `make_square` takes **bohr**. Add the result to the parent's log amplitude.

**Limits:** balanced spins, side of the cell at least $6r_s$, square, cubic or 60 degree triangular. Don't put it on a state that already has a similar field. On crystals refit the strength. Newer outer layers ([mixed-outer-layer](mixed-outer-layer.md)) sit on top of a state that already contains this patch.
