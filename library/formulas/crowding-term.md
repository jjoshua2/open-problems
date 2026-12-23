---
title: Crowding term: several strong neighbors at once
origin: ours
source:
models: HEG2D, HEG3D
status: derived
checked_how: explicit sum over distinct neighbors and the one-electron update tested numerically by Claude, 2026-12-23; matches the evaluator line by line
code: mixed-outer-layer
experiments: V-002, E-009, E-105, V-088, F-005, F-006, F-110
carries_to: Hubbard, tJ
carry_tried: yes
added: 2026-12-23, Claude
---

$$
C=\sum_i\Big(\sum_{j\ne i}w_{ij}\Big)^2-2\sum_{i<j}w_{ij}^2=\sum_i\sum_{j\ne l}w_{ij}w_{il}
$$

$$
\text{inside the outer asinh:}\quad a\sum_{i<j}w_{ij}+b\sum_{i<j}w_{ij}^2+\lambda C,\qquad w=e^{-2t_6/1.5^2}\ \text{(2D)}\quad\text{or}\quad w=|P_{ij}|^2\ \text{(3D)}
$$

**Symbols:** $w_{ij}\ge0$ is a scalar pair weight, $t_6$ and $P$ are in [periodic-distance-and-gaussian-field](periodic-distance-and-gaussian-field.md) and [distinct-neighbor-field](distinct-neighbor-field.md). $C$ is positive, and $\lambda<0$ in every fit, so crowding is penalized.

**What it adds:** the vector field $Z[h]$ vanishes when neighbors balance. $C$ does not, so it sees coordination that $Z$ misses. One close pair alone gives zero.

**One-electron move.** With $c_i=\sum_jw_{ij}$, $d_j=w'_{ij}-w_{ij}$ and $d_i=\sum_{j\ne i}d_j$: $\Delta C=d\cdot(2c+d)-2\sum_{j\ne i}(w'_{ij}-w_{ij})(w'_{ij}+w_{ij})$.

**Holds when:** the pair controls $a$ and $b$ and the older coefficients are refitted along with it, only along the direction the new term induces. $h\to ch$ rescales $\lambda\to\lambda/c^4$ for $w=|h|^2$. A common value of $-1/32$ is a fair starting point for the Pade weight at 74/30, 114/30 and 54/90, not a constant of nature (F-110). The gate is global, so the term is not strictly size consistent.

**In the code:** Pade weight [competition/candidate.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/competition/candidate.py#L14-L28), Gaussian weight [spinsector/trials.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/spinsector/trials.py#L17-L32), update [competition/candidate.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/competition/candidate.py#L46-L56), C++ gradient and Laplacian [competition/crowd.h](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/competition/crowd.h).

**Other problems:** the Hubbard version was tested in N-10, see [lattice-three-site-factors](lattice-three-site-factors.md). t-J and J1-J2 are untested.
