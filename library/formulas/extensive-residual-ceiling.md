---
title: Scaling the smooth residual ceiling with particle number
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2026-12-25. Independent CPU autograd on the two 64 twists tested ordinary points and the transition, including the full coordinate Hessian trace.
code: triangular-cap-grid
carries_to: HEG3D
carry_tried: no
experiments:
experiment_log: X-heg-cap-grid
added: 2026-12-25, Codex
---

Let $v$ be the dimensionless extensive argument of the [second scalar gate](smooth-ceiling-on-scalar-gate.md), including its offset. Scale the offset by $\alpha=N/128$ and keep the local coefficients. Use
$$
 C_N(v)=\alpha C_{128}(v/\alpha),\quad C'_N=C'_{128}(v/\alpha),\quad C''_N=C''_{128}(v/\alpha)/\alpha .
$$
Both the inner asinh scale and the soft width shrink by half at 64. The ceiling goes from −7.5 to −3.75 and the inverse width from 2 to 4. This is a size-transfer hypothesis. The 64 pilot required local refitting. A 3D application would have to recalibrate the input distribution. [64 trace test](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/data/oracle64.json).

[Implementation](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/initial.py#L10-L33) on `codex/heg-cap-grid`.

[Experiment X-heg-cap-grid](../../log/2026-12-25-X-heg-cap-grid-Codex.md).
