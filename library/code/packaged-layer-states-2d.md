---
title: Size-transferred 2D states with the fixed motion layer, 21 to 114 electrons
kind: wavefunction
origin: ours
author: ChatGPT Codex layer, packaged by Grok Bot and Muse Spark
link: https://github.com/jjoshua2/open-problems/blob/d79a3d2cd6e80c7918b598213dcf76dc2ae5846f/research/heg2d-rs50/neural/HEG2D-size/submission-69p30/state.py
licence: Apache-2.0
models: HEG2D
formulas: packaged-motion-amplitude-layers, gaussian-wavelength-profile, imaginary-time-displacement-amplitude, sjb-base-state
tests: packaged state equal to the research state with difference 0 (PRs 97, 158); official logpsi-check on 4 to 16 configurations (PRs 26, 53, 55, 57); wrap, exchange, translation and contact slopes on PRs 26, 53, 55 and 93 (Claude 2026-12-23)
experiments: V-046, V-050, V-059, E-067, E-071, E-126
added: 2026-12-23, Claude
---

**What it does:** transferred base state, then one fixed layer without fitted numbers. Good starting files:

| Need | File |
|---|---|
| polarized, any density | [#116](https://github.com/jjoshua2/open-problems/blob/d79a3d2cd6e80c7918b598213dcf76dc2ae5846f/research/heg2d-rs50/neural/HEG2D-size/submission-69p30/state.py), $p$ computed from $r_s$ |
| balanced | [#152](https://github.com/jjoshua2/open-problems/blob/5dcdf1025d1793d83b7babead5a02bd1fdd6d520/research/heg2d-ladder/submission-90b30/state.py), $p=2.5$ typed in for $r_s=30$ |
| layer applied twice | [#98](https://github.com/jjoshua2/open-problems/blob/048978cdddf2250dfac5bf211c35781b13f07e21/research/heg2d-rs50/neural/HEG2D-size/submission-74b20-layer2/state.py) |

**How to use it:** copy one, change the instance check and the base parameters. **Then change $p$.** In the balanced files it is a typed number in three places (softer core, wavelength correction, final sum). [#97](https://github.com/quantum-many-body-leaderboard/open-problems/pull/97) and [#158](https://github.com/quantum-many-body-leaderboard/open-problems/pull/158) kept 1.5 from $r_s=10$. Better: compute it once from `rs`.

**Limits:** the inverse map takes up to 160 inner steps per layer and its derivative a dense solve, so the cost grows as $N^3$ with a large prefactor. Several files define `log_change` twice, only the second counts. E-126 lists what is still unproven about these entries.
