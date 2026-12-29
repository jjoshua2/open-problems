---
title: Separate radial and crystal-axis changes in finite-cell Bragg power
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex, 2026-12-29. Exact reconstruction of the sampled Bragg intensity from centered pair displacements at both sizes.
code: coupled-angular-fields
experiments: Q-06
experiment_log: X-heg-range-direct
carries_to: HEG3D
carry_tried: no
added: 2026-12-29, Codex
---

For reciprocal star G and $r_{ij}$ a centered representative, normalized Bragg power is
$$
N^{-1}+2N^{-2}\sum_{i<j}\overline{\cos(G\cdot r_{ij})}.
$$
The bar averages over the star. Split the sum into radii inside the complete disk of the cell and a remainder. In an annulus lying fully in that disk, subtract the same cosines with the star rotated 30 degrees and normalize by the ensemble mean pair count in that annulus. An isotropic contribution cancels since the vectors have equal length. The rotated vector generally fails periodicity on the whole torus.

Use a common deletion of each chain in both signed ratios when testing the change due to an amplitude multiplier. The [outer annulus](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/mixed.md) spans 2.1–3.4 ideal spacings and is beyond the two radial cutoffs. Changing the local field can still correlate with pairs this far apart. This fixed-axis diagnostic alone cannot establish spontaneous order.
