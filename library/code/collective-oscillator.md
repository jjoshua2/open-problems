---
title: Oscillator price of density-wave changes, no sampling
kind: analysis
origin: ours
author: jjoshua2 with AI agents
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/collective.py
licence: Apache-2.0
models: HEG2D
formulas: collective-oscillator-costs, charge-shell-response-row, equal-variance-smoothing-width, ideal-shell-structure-factor, rpa-charge-jastrow-2d, cost-ratio-density-transport
tests: reproduced by an independent implementation on 2026-12-23 (interaction values, response rows, exponent); replay_spin.sh and replay_modes.sh check the stored arrays
experiments: E-063, E-068, E-069, E-070
added: 2026-12-23, Claude
---

**What it does:** Gives the saving from more map steps, more outer amplitude and both, for any closed-shell square cell, in milliseconds. Also the response of these to the eight charge shells.

**How to use it:** `wave_width.price(cell, rs, "quadrature")` for the interaction, `charge_response.change(cell, delta_p)` for a small shell change, `charge_response.transport(...)` for a new density. Cells are named like `29_P_29_0_08`: N, boundary, up, down, r_s in two digits. Run from the study folder: `source env.sh`, then `bash compile.sh` (g++, numba, JAX with x64). It imports helpers from sibling study folders, so take the whole branch, not one file. Main files: [charge_response.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/charge_response.py), [wave_width.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/wave_width.py), [gradient_rule.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/gradient_rule.py), [star_law.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/star_law.py) (the last one handles triangles).

**Limits:** The absolute motion and amplitude costs are wrong by tens of µHa per electron, sometimes in sign. Trust the interaction and changes at fixed nodes. The six flow speeds are built in, so a different map needs its own transport factor.
