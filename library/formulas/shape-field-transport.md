---
title: Transport three-mode charge kernels by radial labels and recalibrate on the target
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2027-01-01. All 263 target labels matched. One million fresh 64-electron observations at radius 33 recovered 67.8 and 77.0 percent of the refit gains for fluid and crystal. Both gains also passed independent raw tests.
code: direction-charge-rows
experiments: Q-06
experiment_log: X-heg-shapetransfer64
carries_to: HEG3D
carry_tried: no
added: 2027-01-01, Codex
---

Start from [projected triangle densities](projected-shape-triangles.md). A translation-invariant three-body kernel with two independent reciprocal sums has a volume factor $V^{-2}$. At fixed density retain the same $1/(12N^2)$ convention in each cell. Keep only the donor's radial coefficients matched by sorted length bin. Recompute the projection against the old gradients and the cap center on the target. This gives a conditional prediction of the extra field. Only the normalization follows from the Fourier convention. Matching the optimal coefficients is empirical.

For signed samples of $s$ sharing a common Core, a bounded translation-invariant log change $H_s$ gives Core weights $w_s e^{-2H_s}$. For any second field $J$ on this Core, reweight by $e^{2J}$ and score $E_{Core}+K|\nabla J|^2$. A midpoint of capped fields uses their average gradient before taking the norm. Retain the cross product. Normalize each independent source separately. Delete complete chains in the ratio of gains. See the [equations and limits](https://github.com/jjoshua2/open-problems/blob/84932ce6186c2fb2bcf202e409e5907cbb2b189e/research/heg-periodic-fields/map64/README.md).
