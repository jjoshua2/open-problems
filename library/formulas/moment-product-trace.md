---
title: Laplacian of a real product using complex gradient contractions
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex, 2026-12-28. Matched 151 earlier values, gradients and traces, weighted fourth-degree finite differences and actual determinant checks.
code: angular-derivatives-heg
experiments:
experiment_log: X-heg-flex-tail
carries_to: HEG3D
carry_tried: no
added: 2026-12-28, Codex
---

For each center let $U_i$ denote a complex local field in slot i, already conjugated when appropriate. Pad a short product with constants. For Cartesian coordinates x of all particles,

$$
 \Delta\operatorname{Re}\prod_i U_i=
 \operatorname{Re}\left[\sum_i(\Delta U_i)\prod_{k\ne i}U_k+
 2\sum_{i<j}G_{ij}\prod_{k\ne i,j}U_k\right],
 \qquad G_{ij}=\sum_x (\partial_x U_i)(\partial_x U_j).
$$

The matrix is symmetric without implicit conjugation. Derivatives of the central electron are the negative sum over its neighbors, so their squares include distinct-neighbor terms. Accumulate G once per center for all monomials. Repeated slots each contribute. [Implementation](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/wide.cpp#L12-L133) and [controls](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/data/wideControl.json).

For the [bounded log](saturated-local-moments.md) write $J=L\tanh(y/L)$, $t=\tanh(y/L)$ and $s=1-t^2$. Then $\nabla J=s\nabla y$ and $\Delta J=s[\Delta y-2t|\nabla y|^2/L]$. The real-space product rule also applies to differentiable spherical fields in three dimensions, our inference.
