---
title: Nonlinear reciprocal response of a polarized liquid with plane-wave orbitals
origin: ours
source:
models: HEG2D
status: derived
checked_how: Exact zero-extension parity, nonzero parameter derivatives and independent signed JAX coordinate tests
code: square-rounds-controls
carries_to: HEG3D
carry_tried: no
experiments:
experiment_log: X-heg-window21
added: 2026-12-29, Codex
---

On a square of side $\sqrt{\pi N}$ in scaled coordinates, the triangular first-star magnitude corresponds to squared integer index $2N/\sqrt3$. Polarized $2k_F$ corresponds to $4N/\pi$. At $N=21$ choose shells 17, 20, 25 and 26, distinct from those of the existing long-wave term. On each round's coordinates $z$ form $A_k=N^{-1}\sum_i e^{ikz_i}$ and $Q_s=\operatorname{mean}_{k\in s}|A_k|^2$. With a fixed magnitude $k_s$ on each shell, add
$$
U=N\sum_s\sum_{p=1}^3 f_{sp} Q_s^p,\qquad
\delta z_i=\sum_s\sum_{p=0}^2 m_{sp}Q_s^p N\nabla_i Q_s/k_s^2.
$$
Use the scalar term at final coordinates too, with independent parameters at each round. Keep the fluid determinant. No ramp or lattice origin is required.

Claude's [original state](https://github.com/jjoshua2/open-problems/blob/feb32fbdaeeee386b8d81034cb35e77aefdba446/qmbl-gas-rounds/state.py#L181-L193) supplies the operator. [Liquid specialization](https://github.com/jjoshua2/open-problems/blob/e66a764101315b8b5f78dae9884ed33360a52f68/research/heg-periodic-fields/window21/extend.py), [limits](https://github.com/jjoshua2/open-problems/blob/e66a764101315b8b5f78dae9884ed33360a52f68/research/heg-periodic-fields/window21/density.md) and [zero tests](https://github.com/jjoshua2/open-problems/blob/e66a764101315b8b5f78dae9884ed33360a52f68/research/heg-periodic-fields/window21/data/startrain.json). The opportune shells depend on dimension and cell. Adapting the 3D star selection is our inference.
