---
title: Kinetic balance without imposing zero residual in a two-law bridge
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex, 2026-12-28. Solved independent direct and guide pairs on 576 paths, tested synthetic moments, the root derivative and normalization identity.
code: paired-guide-normalization
experiments:
experiment_log: X-heg-flex-tail
carries_to: HEG3D
carry_tried: no
added: 2026-12-28, Codex
---

Let p be normalized squared trial amplitude, $q=|\nabla\log|\psi||^2$ in scaled units, $a=1+q/(3N)$, $Z=\langle a\rangle_p$ and $g=pa/Z$ the normalized [guide](kinetic-guide-distribution.md). Use equal mass for independent p and g ensembles. Brackets without subscript denote this mixture. Fit Z with

$$
 u=\frac Z{Z+a},\qquad\langle u\rangle=\tfrac12,\qquad
 \widehat{A}=2\langle u A\rangle,\quad
 \widehat{B}=\widehat{T}-3KN(Z-1).
$$

Here T is local kinetic energy in µHa/e, $K=500000/(N r_s^2)$, and $B=T-Kq$. At the root $2\langle ua\rangle=Z$ exactly on the sample. There is no constraint setting B to zero. At a regular simple node, uq stays bounded. Recompute the root on each chain deletion, preserving half the mixture mass per source. For direct comparison under a common law, separately normalize weights $a/(1+a)$ on p and $1/(1+a)$ on g. Both target density proportional to $pa/(1+a)$. A mean under that law need not be a physical variational estimate.

[Solver and influence functions](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/nodal.py#L62-L142) · [derivation and tests](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/kinetic.md). The normalization argument requires a known integrable positive density ratio. Three-dimensional HEG use is our inference.
