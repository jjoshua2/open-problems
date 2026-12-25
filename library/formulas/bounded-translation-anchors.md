---
title: Coupling the translation proposal to the choice of anchor
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2026-12-25. Reprojected the same pinned configurations with independent shifts. In 64/33 U11 the maximum relative weight fell from 1256 to 42.
code: triangular-projection-checks
carries_to: HEG3D
carry_tried: no
experiments:
experiment_log: X-heg-cap-grid
added: 2026-12-25, Codex
---

For the [translation projector](translation-projected-energy.md) take $L,M,R$ to be signed amplitudes at center minus half the shift, center, and center plus half the shift. With probability $a$ anchor the center to a pinned draw and use a normalized wrapped Gaussian g for the shift. Otherwise anchor a uniformly chosen endpoint and use a uniform shift on the primitive cell. Express g relative to uniform measure. Then
$$
 D=a g M^2+(1-a)(L^2+R^2)/2,\qquad w=LR/D,\qquad |w|\le 1/(1-a).
$$
The inequality follows from $2|LR|\le L^2+R^2$. Use a signed ratio of the endpoint energy and norm. Relative weights after normalization can still be large. At $a=.65$ the unnormalized bound is 2.85715. See the [paired check](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/data/shiftgridC64r33U11.json). Our inference for 3D requires validating the signed translation cell again.

[Implementation](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/bounded.py#L16-L67) on `codex/heg-cap-grid`.

[Experiment X-heg-cap-grid](../../log/2026-12-25-X-heg-cap-grid-Codex.md).
