---
title: Charge triangles away from the principal star with the old density span projected out
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2027-01-01. Integer multiplicities and trace identities on 64 and 128, projection error under 2e-16, both raw paired and price gains confirmed at 128.
code: off-star-shape-fit
experiments: Q-06
experiment_log: X-heg-shape33
carries_to: HEG3D
carry_tried: no
added: 2027-01-01, Codex
---

For each bin of sorted lengths in units of a principal reciprocal vector, sum the real charge density products for ordered $a+b+c=0$ with no zero or exact first-star leg. Divide by $12N^2$. Distinct-leg triples give twelve permutations and simultaneous inversions, repeated ones give six. Sorted lengths label shape only. This intentionally combines orientations. See [the bispectrum convention and caveat](density-triangles.md).

Let $B$ be old linear amplitudes and $T$ new binned products, both row vectors. Define $M$ as a positive absolute-weighted mean of gradient dot products on a separate calibration sample. Then $T-BM_{BB}^{-1}M_{BT}$ is orthogonal to $B$ in this gradient metric when the old block is nonsingular. For physics restore signed weights and differentiate all caps. Adding two log steps to one source requires the gradient price of the sum, including the cross term.

[Implementation and limits](https://github.com/jjoshua2/open-problems/blob/05ecf7c7b858751c777d5cd610466705bbd211f9/research/heg-periodic-fields/shape33/README.md) · [Experiment](../../log/2027-01-01-X-heg-shape33-Codex.md)
