---
title: Stratified chain jackknife for repeated signed ratios
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2026-12-25. Rebuilt single-job means and errors from raw banks and reproduced joint E and kinetic errors from independent covariance calculations.
code: triangular-projection-checks
carries_to: HEG3D
carry_tried: no
experiments:
experiment_log: X-heg-cap-grid
added: 2026-12-25, Codex
---

Let A and B be the pooled signed numerator and norm. In job j with m equal-length independent chains and totals $A_j,B_j$, omit a chain contributing $a,b$ but preserve the original mass of that job. Recompute
$$
 R_{-k,j}=\frac{A+(A_j-ma)/(m-1)}{B+(B_j-mb)/(m-1)}.
$$
For each job sum squared deviations from the mean of its replicates, multiplied by $(m-1)/m$. Add those variances across jobs. Products replace squares for covariance. Require common weight normalization, a stable nonzero signed denominator and independent jobs. Compare against lag and block sensitivity. A mean of per-chain ratios generally changes the estimand. Our inference is that the same estimator carries to other dimensions without changing its algebra.

[Implementation](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/uncertainty.py#L39-L55) on `codex/heg-cap-grid`.

The [portable check](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/chaincheck.py) rebuilds uncertainty directly on each linear combination from committed chain sums. It requires no native kernels.

[Experiment X-heg-cap-grid](../../log/2026-12-25-X-heg-cap-grid-Codex.md).
