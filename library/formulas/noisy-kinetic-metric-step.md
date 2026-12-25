---
title: Apparent gain from noisy forces in a damped kinetic step
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2026-12-25. At 128/30 in the first fluid update the estimated force-noise term was 2.07 of 2.21 predicted microhartree per electron. Subsequent tests of density averaging showed a held-out gain.
code: triangular-cap-grid
carries_to: HEG3D
carry_tried: no
experiments:
experiment_log: X-heg-cap-grid
added: 2026-12-25, Codex
---

Let the empirical force $\hat b$ average two independent twists and use $d=-fH^{-1}\hat b$ with positive definite damped kinetic metric H and step fraction f. Compare the apparent decrease $-2\hat b^T d-d^TGd$ with the same expression using population force b at the same d. At fixed H and f with unbiased force the expectation of the difference is
$$
 2f\,\mathrm{tr}\big(H^{-1}\mathrm{Cov}(\hat b)\big).
$$
For m chains per twist, estimate the covariance by summing within-twist centered outer products of chain forces divided by $4m(m-1)$. This is a diagnostic. A fitted metric, empirical centering, step limits, nodal poles and curvature of the reweighted energy can violate the assumptions. Use independent direct tests. Our inference is that the diagnostic could also flag overfitting in 3D.

[Implementation](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/optimize.py#L88-L126) on `codex/heg-cap-grid`.

[Experiment X-heg-cap-grid](../../log/2026-12-25-X-heg-cap-grid-Codex.md).
