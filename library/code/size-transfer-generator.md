---
title: Generate a trial state for a new electron number from the 26-electron one
kind: wavefunction
origin: ours
author: jjoshua2 with AI agents
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/action_state.py
licence: Apache-2.0
models: HEG2D
formulas: charge-transfer-across-size, spin-conversion-half-contrast
tests: checkpoint check at the source size, orbit-sum and spectrum identities in convention.py, inverse-map check of sign, log and gradient (adapter_errors.json, gradient error below 3e-12); doubling of size_rule.py confirmed by running it on 2026-12-23
experiments: V-057, V-058, V-059, E-058, E-059, E-062
added: 2026-12-23, Claude
---

**What it does:** Builds pair, backflow and charge-shell parameters for 18 to 58 balanced or 29 and 37 polarized electrons at r_s 30 (and 29 at 35) with no fit at the target, and the JAX state that uses them with the eight-step map.

**How to use it:** `action_state.generate(n, polarized, rs)` then `action_state.build(instance)`. For other densities see `generate` in [wave_state.py generate](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/wave_state.py#L14-L15) and [predict25.py trial](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/predict25.py#L12-L22). Run from the study folder: `source env.sh`, then `bash compile.sh` (g++, numba, JAX with x64). It imports helpers from sibling study folders, so take the whole branch, not one file.

**Limits:** **Do not use `portable.generate` alone for new work**: it still has the doubled charge compensation of [size_rule.py candidates](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/size_rule.py#L46-L61). The generators in this entry correct it. Only eight charge shells are carried, only closed shells at Gamma, only the tested cells are accepted.
