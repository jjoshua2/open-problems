---
title: Backflow beyond half the cell, from plane waves
origin: ours
source: kwon-1998
models: HEG3D
status: checked
checked_how: Claude, 2026-12-24. Hand-written gradient, Laplacian and parameter derivatives against finite differences (relative error 4e-7) and the local energy against the official verifier's forward Laplacian and Hessian at 14 and 38 electrons (2e-5 microhartree per electron)
code:
experiments: E-275
carries_to: HEG2D
carry_tried: yes
added: 2026-12-24, Claude
---

$$
y_i=r_i+\sum_j\eta_{s}(r_{ij})\,d_{ij}+\sum_{G\in\text{half set}}G\Big[\sin(G\!\cdot\! r_i)\,(b_mC_G+c_mz_iC^z_G)-\cos(G\!\cdot\! r_i)\,(b_mS_G+c_mz_iS^z_G)\Big]
$$

$$
C_G=\sum_j\cos G\!\cdot\! r_j,\quad S_G=\sum_j\sin G\!\cdot\! r_j,\quad C^z_G=\sum_jz_j\cos G\!\cdot\! r_j,\quad S^z_G=\sum_jz_j\sin G\!\cdot\! r_j
$$

**Symbols:** $m$ is the shell of $G$, $z_i=\pm1$ the spin, $\eta_s$ the usual polynomial that ends at half the cell. $b_m$ and $c_m$ are one charge and one spin number per shell. The bracket is $\sum_j(b_m+c_mz_iz_j)\sin(G\cdot r_{ij})$.

**Why:** the usual backflow is cut off at half the cell, but at high density the true one reaches further. This term adds the missing part. It is smooth at contact, so it changes no cusp and a zero contact slope of $\eta$ stays zero.

**Local energy:** $\partial y_i/\partial r_j$ gets $-\sum_G GG^T(b_m+c_mz_iz_j)\cos(G\cdot r_{ij})$, the own block the opposite sum, and $\nabla^2y_i$ gets $-2|G|^2$ times each term. Cost: one pass over $N^2$ pairs per $G$, small next to the determinants.

**Gain in 3D cubes** (µHa per electron, 8 shells, 16 numbers, training values against the same state without the term):

| electrons | rs 0.5 | rs 1 | rs 2 | rs 5 | rs 10 | rs 20 |
|---:|---:|---:|---:|---:|---:|---:|
| 66 | | about 500 | 213 ± 34 | 24 ± 11 | 21 ± 4 | 8 ± 2 |
| 114 | 1121 ± 186 | 338 ± 73 | 152 ± 31 | 38 ± 7 | 9 ± 3 | 5 ± 2 |
| 162 | | 130 ± 37 | | 8 ± 8 | 4 ± 4 | |

It pays most in small dense cells, where half the cell is short.

**Related:** the 2D state of [repeated backflow](iterated-backflow-with-three-electron-features.md) has a term of this kind in its first stage. Code: branch `claude-q14-cubes-20261223`, `research/heg3d-cubes/claude-q14/longrange/`.

## Changes

2026-12-29, Codex. The [66-electron refits](../../log/2026-12-24-X-refit-3d-cubes-CLAUDE.md) in E-275 combined this term with capped three-body terms. [F-172](../../log/2026-12-24-X-refit-sc66-rs10-MUSE.md) had a noisy pilot. Neither isolates the incremental gain of the capped term.
