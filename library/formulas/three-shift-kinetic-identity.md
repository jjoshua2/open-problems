---
title: Three translated densities for the raw nodal kinetic residual
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2026-12-25. Reindexed a periodic sine grid to machine precision and tested both twists on the frozen and refitted 128/30 fluid.
code: triangular-kinetic-checks
carries_to: HEG3D
carry_tried: no
experiments:
experiment_log: X-heg-cap-grid
added: 2026-12-25, Codex
---

Draw X from $p=|\psi|^2$ and independently take offsets $a_0=0,a_1=h u,a_2=h(u+\sqrt3 v)/2$ for standard normals u,v in configuration space and h=.043 in scaled coordinates. For any integrable periodic F,
$$
 E_p F= E\sum_{i=0}^2\frac{p(X+a_i)F(X+a_i)}{\sum_{j=0}^2p(X+a_i-a_j)}.
$$
Change variables to $X+a_i$ in each term. For the kinetic residual the numerator $pF$ is bounded at a simple node. At a transverse common zero the denominator is quadratic in three normal coordinates, giving a locally integrable second moment. Other zeros and overlap still need tests. A [single large negative observation](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/data/mixgridG128r30T10.json) illustrates the practical limit. Our inference is that any periodic dimension permits the same change of variables.

[Implementation](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/mixture.py#L12-L63) on `codex/heg-cap-grid`.

[Experiment X-heg-cap-grid](../../log/2026-12-25-X-heg-cap-grid-Codex.md).
