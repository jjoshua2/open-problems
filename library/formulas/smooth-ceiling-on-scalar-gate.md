---
title: Soft upper limit on a logarithmic amplitude gate
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2026-12-24, Q-06. Compared value, gradient and kinetic trace with an independent scalar subtraction across both observed populations. See capTest.json.
code: gated-gas-restarts
experiments: Q-06
carry_tried: no
carries_to: HEG3D
added: 2026-12-24, Codex
---

For a dimensionless scalar log-amplitude block $B$, a ceiling $b$ and sharpness $\lambda>0$, use
$$
C=B-\lambda^{-1}\log(1+\exp(\lambda(B-b))),\qquad h=[1+\exp(\lambda(B-b))]^{-1}.
$$
Its gradient is $h\nabla B$. Its Laplacian is $h\Delta B-\lambda h(1-h)|\nabla B|^2$. Use logaddexp or split off the positive part of the exponent. This is an actual change in the trial amplitude. The zero set is unchanged at finite smooth points. A spin-independent permutation scalar preserves spin purity.

Q-06 used the second [angular block](gated-pair-dipole-quadrupole-block.md) in the 128-electron polarized gas at 30. Its output was near −9.8 in ordinary configurations and +5.3 on another long-lived population. The empirical settings $b=-7.5$ and $\lambda=2$ suppress the latter. Recheck both populations using [paired starts](../code/gated-gas-restarts.md). The ceiling depends on the arbitrary offset of the log amplitude. It is not transferable as a number. In three dimensions a different gate distribution and range would need testing, our inference.

[Derivative implementation](https://github.com/jjoshua2/open-problems/blob/9402be1c96c87d7f1dedfee45be4d01548e8fb97/research/heg-periodic-fields/day/ceiling.py).
