---
title: Estimating the useful force signal from off-diagonal batch products
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2026-12-26. Computed three independent projected forces at 128/31 in each phase, checked product symmetry and measured changes on held-out jobs.
code: projected-density-response
experiments:
experiment_log: X-heg-guide31
carries_to: HEG3D
carry_tried: no
added: 2026-12-26, Codex
---

For a scalar log-amplitude coordinate vector let $f$ be half the energy gradient and G the kinetic metric, in µHa/e for dimensionless parameters. Let $R=(G+\lambda\,\mathrm{diag}G)^{-1}$ be a damped inverse fitted on separate data. Suppose B independent batch estimates $f_i$ have the same mean f conditional on R. Then
$$
 A=\frac{\sum_{i\ne j} f_i^T R f_j}{B(B-1)}
 \quad\text{has expectation}\quad f^T R f.
$$
The cross terms factor by independence. Diagonal terms also contain noise. With $d=-R\bar f$, the surrogate gain $2aA-a^2d^TGd$ gives step $a=A/(d^TGd)$ before truncation and amplitude limits. No assumption of equal variances is needed for the expectation. The clipped step and its predicted gain are subject to selection bias, finite-ratio errors and missing energy curvature. Test on independent samples. Our inference is that the approach can transfer to 3D with a stable positive metric and independent forces.

[Implementation](https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/crossfit.py) · [Estimator](https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/method.md) · [Experiment](../../log/2026-12-26-X-heg-guide31-Codex.md)
