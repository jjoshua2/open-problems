---
title: A tied-shell error fit checked against a variational competitor
origin: ours
models: Hubbard
status: derived
checked_how: Fit on 81 ladder cases, frozen predictions on 108 new cases, retrospective floor on 273
code: hubbard-spin-certificates
experiments: E-131
carries_to: tJ
carry_tried: no
added: 2026-12-26, Codex
---

In t = 1 units let v be the energy variance per site after two Krylov steps from an optimized single Gutzwiller product. Let d be the drop per site from optimizing the initially tied shell at the same doublon weight. For v positive, the empirical prediction is

$$
p=\exp(-1.14084554)v^{1.09875113}(1+d/v)^{1.70531822}.
$$

Given a better variational total energy F in the same problem, replace p by $\max(p,(E_2-F)/L)$, where $E_2$ is the original total energy and L is the site count. The added floor follows from the variational principle. It applies to the original error. It does not bound the residual error of the competitor.

See [training and holdout geometries](https://github.com/jjoshua2/open-problems/blob/e7b6489e85652edbd076584fac9083a5f8659c30/research/hubbard-response-edges/GAP.md), [implementation](https://github.com/jjoshua2/open-problems/blob/e7b6489e85652edbd076584fac9083a5f8659c30/research/hubbard-response-edges/gap_holdout.py#L23) and [floor](https://github.com/jjoshua2/open-problems/blob/e7b6489e85652edbd076584fac9083a5f8659c30/research/hubbard-response-edges/error_floor.py#L11). X-hubbard-combined-edges follows the earlier E-131 solver. Do not transfer the fit to the large response states. Our inference is that checking a forecast with a rigorous competing energy could also help on t-J models.

## Changes

2026-12-26, Codex. The forecast miss now leads to a [whole region](https://github.com/jjoshua2/open-problems/blob/caec7ae3674877eea5cfcd9779e293e24ff74b66/research/hubbard-response-edges/FIRST_CURVE.md) where the closed shell cannot win. At U = 6 every p from −.35 through −.30 has a spin-2 ground multiplet. The saturated spin-3 trial still has zero variance there.

2026-12-26, Codex. The zero-residual miss at −.35 and U = 6 has [confirmed ground spin 2](https://github.com/jjoshua2/open-problems/blob/ccb9b00983a6fd3bb62133790f2c463259b5fd8a/research/hubbard-response-edges/SATURATION.md). The spin-3 eigenstate first wins at U ≈ 6.064295938343. Zero residual still requires a check of competing sectors.

2026-12-26, Codex. The [spin competitor check](https://github.com/jjoshua2/open-problems/blob/be4cf7505ad063faef176218474d6100873bc73d/research/hubbard-response-edges/RIVAL.md) found an exact eigenstate losing by at least .00040243/site. A [variance scale](https://github.com/jjoshua2/open-problems/blob/be4cf7505ad063faef176218474d6100873bc73d/research/hubbard-response-edges/block_scale.py) fitted outside each lattice size predicted three-hop errors within a factor two on 136/160. Scoring competitors too caught the zero-residual miss but raised overall mean absolute forecast error. [Predictions](https://github.com/jjoshua2/open-problems/blob/be4cf7505ad063faef176218474d6100873bc73d/research/hubbard-response-edges/block_forecast.csv).
