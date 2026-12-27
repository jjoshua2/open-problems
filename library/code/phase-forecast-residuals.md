---
title: Check shared target covariance in four frozen phase-gap forecasts
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/residuals.py
licence: Apache-2.0
models: HEG2D
formulas: phase-gap-endpoint-forecast, stratified-signed-chain-errors
tests: Freeze and input hashes, analytic residual covariance in all law blocks and four retained directions for each law and estimator.
experiments:
experiment_log: X-heg-cross-motion
added: 2026-12-27, Codex
---

**What it does**

[residuals.py](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/residuals.py#L17-L98) on **codex/heg-cross-motion** reads the [primary and bounded forecasts](phase-gap-forecast.md). Each of four laws uses the same vector $y$ of measured fluid minus crystal gaps in µHa/e at 64/31, 64/32, 128/31, 128/32. With predictions $p_i$, residuals $d_i=y-p_i$ and independent endpoint and interior chains, check every law pair $i,j$ including off-diagonal blocks,

$$
\operatorname{Cov}(d_i,d_j)=\operatorname{Cov}(p_i,p_j)+\operatorname{diag}(\operatorname{SE}(y)^2).
$$

For each law report $d_i^T C_i^+ d_i$ with $C_i$ its chain covariance. The pseudoinverse keeps eigenvalues above $10^{-10}$ of the maximum. Reject appreciable residuals outside that subspace.

**How to use it**

From **research/heg-periodic-fields** after freezing and scoring both estimators for R0/R1, run in a disposable copy with the result path free.

~~~bash
source motion/env.sh
research_cpu motion/residuals.py
~~~

[Residuals and conditional errors](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/data/residualsR0R1.json) require only summary files. For example the linearQ statistic is 2.018 for ordinary shifts and 2.284 for bounded shifts, each rank four.

**Limits**

The [64/30 endpoint overlap failure](crystal-outlier-replay.md) affects all primary laws except frozen33 at 64. The bounded sensitivity uses the same draws post hoc. The covariance is estimated. Treat these correlated statistics as diagnostics only. They cannot select a law or establish a transition.

[Experiment X-heg-cross-motion](../../log/2026-12-27-X-heg-cross-motion-Codex.md).
