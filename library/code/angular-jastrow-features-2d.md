---
title: Three- and four-electron angular Jastrow features in 2D, O(N^2)
kind: kernel
origin: ours
author: Grok Bot, base state by patunz
link: https://github.com/jjoshua2/open-problems/tree/02b5cea53e2e459f139136103f1ed5338f3d6322/qmbl-heg2d-three-body
licence: Apache-2.0
models: HEG2D
formulas: angular-neighbor-features-2d, cross-width-and-four-electron-features-2d, sjb-base-state
tests: blind and spin-split features equal explicit sums over triples to 5e-16 (Claude 2026-12-23); full state equal to an independent NumPy evaluation to 4.2e-14 on 64 configurations (PR 39); wrap, exchange, translation on PRs 39, 66 and 130 (Claude 2026-12-23)
experiments: V-067, V-068, V-069, V-071, F-130
added: 2026-12-23, Claude
---

**What it does:** `make(...)` returns a function from positions to features. The state is the unchanged patunz state times $e^{c\cdot S}$, so a new coefficient set can be fitted on stored samples.

| File | Features |
|---|---|
| [features3.py](https://github.com/jjoshua2/open-problems/blob/02b5cea53e2e459f139136103f1ed5338f3d6322/qmbl-heg2d-three-body/features3.py) | blind, any $m$ and widths |
| [features_ext.py](https://github.com/jjoshua2/open-problems/blob/02b5cea53e2e459f139136103f1ed5338f3d6322/qmbl-heg2d-three-body/features_ext.py) | cross-width, triangles, quartic |
| [features_spin3.py](https://github.com/jjoshua2/open-problems/blob/77dc3fa234270556a3f0dc7e85ad70d52961ec36/qmbl-heg2d-74b-transfer-spin3/features_spin3.py) | 15 blind and 45 split by spin |
| [state.py](https://github.com/jjoshua2/open-problems/blob/77dc3fa234270556a3f0dc7e85ad70d52961ec36/qmbl-heg2d-74b-transfer-spin3/state.py) | product state for larger cells |

**How to use it:** copy the folder, call `build(instance)`, then `apply(params, x)` with $x$ in bohr, spin up first. For a fit, evaluate the features on samples and solve the regularized linear problem of [amplitude-step-and-block-solve](../formulas/amplitude-step-and-block-solve.md).

**Limits:** use the 45 split features **or** the 15 blind ones, not all 60: they have rank 45. Fitting scripts are not published. Coefficients carry a $1/N$, so multiply by the ratio of electron numbers when you change the cell.
