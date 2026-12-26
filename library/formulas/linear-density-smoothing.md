---
title: Sharing fixed-node density amplitudes across the HEG density grid
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2026-12-26. Verified the affine moments and the leave-out identity on both sizes. Compared correlated energies against the same-density Smooth coefficients.
code: projected-density-response
experiments:
experiment_log: X-heg-guide31
carries_to: HEG3D
carry_tried: no
added: 2026-12-26, Codex
---

Use the same phase, cell and ordered Fourier basis. Let $w_i$ denote the dimensionless log-amplitude coefficients at scaled density parameter $r_i$ and $y_i=w_i/\sqrt{r_i}$. At target $r_*$, define a matrix with rows $X_i=(1,r_i-r_*)$ and interpolation weights $h=(1,0)(X^TX)^{-1}X^T$. The fitted vector is $\sqrt{r_*}\sum_i h_i y_i$. To omit a training row at the target, replace its weight with zero and divide the remaining weights by $1-h_*$. This follows by removing a rank-one term from the normal matrix. Both rules give the exact answer for affine dependence of the scaled coefficients. This is an empirical regularization assumption.

For the HEG grid 30 to 33 at 31, the weights are $(4,3,2,1)/10$ and $(4,0,2,1)/7$. Under independent equal-variance coefficient errors, the variance multipliers are .30 and $3/7$. Shared parents and changing curvature limit that model. Keep the envelope, backflow and determinant at their target-density settings. A leave-out prediction covers the Fourier block alone. Our inference is that 3D needs a consistent mesh and a separate density scaling test.

[Implementation](https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/transfer.py) · [Checks](https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/method.md) · [Experiment](../../log/2026-12-26-X-heg-guide31-Codex.md)
