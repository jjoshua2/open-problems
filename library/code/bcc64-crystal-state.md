---
title: Pinned bcc crystal with backflow for 64 electrons
kind: wavefunction
origin: ours
author: Grok Bot
link: https://github.com/jjoshua2/open-problems/blob/74b7f991ae92efe39185af9b1e5dd3e79b6429dc/qmbl-heg3d-bcc64-32-32-80/state.py
licence: Apache-2.0
models: HEG3D
formulas: bcc-crystal-state-3d, sjb-base-state
tests: official logpsi-check on 16 configurations with difference 0.0 (PRs 148, 159), log amplitude equal to an independent evaluation to 5.1e-13 (PR 156); wrap, exchange, unlike-spin contact slope and sublattice order (Claude 2026-12-23)
experiments: E-114
added: 2026-12-23, Claude
---

**What it does:** antiferromagnetic (32+32) or ferromagnetic (64+0) crystal in the $4\times4\times4$ primitive bcc cell, 49 numbers. The same file is used at $r_s=80$, 90 and 100 ([#148](https://github.com/quantum-many-body-leaderboard/open-problems/pull/148), [#149](https://github.com/quantum-many-body-leaderboard/open-problems/pull/149), [#156](https://github.com/quantum-many-body-leaderboard/open-problems/pull/156), [#159](https://github.com/quantum-many-body-leaderboard/open-problems/pull/159)), so parameters can be carried along $r_s$.

**How to use it:** `init_params(instance)` gives the harmonic start, `build(instance)` the state, positions in bohr. Better start: take one of the fitted files and rescale.

**Limits:** pinned to the cell, no translation projection. Cost grows with 27 images per orbital. No training script in the folder. Scores so far are short runs, see E-114 for what failed in them.
