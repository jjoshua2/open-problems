---
title: 2D states with the 20-term periodic field and a true cap
kind: wavefunction
origin: ours
author: ChatGPT Codex field on Grok Bot states
link: https://github.com/jjoshua2/open-problems/tree/0a59166256203d34ff0f0f73daa18f78e3cedfd4/qmbl-heg2d-periodic-fields
licence: Apache-2.0
models: HEG2D
formulas: bounded-periodic-field-2d, angular-neighbor-features-2d, gated-pair-dipole-quadrupole-block, sjb-base-state
tests: JAX equal to an independent NumPy evaluation to 1.5e-13 (PRs 45, 47) and 6.4e-13 (PR 43); wrap, exchange, translation, contact slopes and the size of the cap argument on all three (Claude 2026-12-23)
experiments: E-094, E-093, V-101
added: 2026-12-23, Claude
---

**What it does:** [state.py](https://github.com/jjoshua2/open-problems/blob/0a59166256203d34ff0f0f73daa18f78e3cedfd4/qmbl-heg2d-periodic-fields/state.py) serves 26 electrons at $r_s=10$ and 37 at $r_s=20$ ([#45](https://github.com/quantum-many-body-leaderboard/open-problems/pull/45), [#47](https://github.com/quantum-many-body-leaderboard/open-problems/pull/47)). [The 42-electron file](https://github.com/jjoshua2/open-problems/blob/6b5e5ce13673d3b9ff8eaa7475fbf159d2411c4b/qmbl-heg2d-42b30-refit/state.py) adds the gated block for $r_s=30$ ([#43](https://github.com/quantum-many-body-leaderboard/open-problems/pull/43)).

**How to use it:** `build(instance)`, positions in bohr. The field is 20 linear coefficients inside a cap, so refit them on stored samples, then set the constant so that the mean argument is zero.

**Limits:** in #43 the constant is off and the cap bends the correction on ordinary configurations. See [bounded-periodic-field-2d](../formulas/bounded-periodic-field-2d.md). No README in the folder of #45 and #47, the PR text is the only description.
