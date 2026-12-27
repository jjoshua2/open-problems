---
title: Freeze and score correlated gap predictions across radii and twists
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/forecast.py
licence: Apache-2.0
models: HEG2D
formulas: phase-gap-endpoint-forecast, stratified-signed-chain-errors, scaled-coordinate-rs-transfer
tests: Scored both frozen endpoint artifacts on the R0/R1 interior and audited residual covariance. The conventional 64/30 endpoint failed the overlap check. No law was selected.
experiments:
experiment_log: X-heg-cross-motion
added: 2026-12-27, Codex
---

On `codex/heg-cross-motion`, [forecast.py](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/forecast.py#L46-L121) reads R0 and R1 summary files for gas and crystal, both twists, at 64 and 128. It constructs the joint energy and kinetic covariance by deleting one chain at a time. At a fixed common block width with identical denominator and partition, twice their covariance equals the energy variance plus kinetic variance minus potential variance. Propagate each width through the contrast before taking the maximum. Reusing endpoints couples the middle radii and all forecast residuals.

Source `motion/env.sh` in the HEG research root. With 30 and 33 [readouts](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/forecast.md) ready, run `research_cpu motion/forecast.py freeze` and `research_cpu motion/forecast_bound.py freeze`. Preserve both files. Once 31 and 32 readouts exist, use `score` in each command. Scoring rebuilds the endpoint artifacts before opening the interior results. Residuals are observed minus predicted. The earlier D results were known. The endpoint rules were frozen before the new interior R0/R1 observations. The bounded sensitivity was motivated by the endpoint failure.

The [bounded sensitivity](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/forecast_bound.py#L40-L169) also needs raw crystal day and shift files. It was added after an extreme 64/30 weight. At 64/31 the [ordinary](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/forecastFrozenR0R1.json) chord gave +3.654 ± 2.297 and the [bounded](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/forecastBoundFrozenR0R1.json) chord +1.456 ± .156 µHa/e. Preserve both. Delete the same chain when comparing projections. In the difference of the gaps the gas cancels. Repeated shift proposals share coordinates and cannot supply independent replication.

[Scoring the ordinary chord](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/forecastScoreR0R1.json) gave residuals −2.190 ± 2.306 at 64/31 and +.006 ± .168 µHa/e at 128/31. The [bounded analysis](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/forecastBoundScoreR0R1.json) gave −.019 ± .251 and −.044 ± .176 respectively. The ordinary 64/30 crystal R1 twist 11 had [weight ESS fraction .00238](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/outlier.md). Its chord lacked an in-range 64 root. All samples remain in the archive.

[residuals.py](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/residuals.py) combines the four archived endpoint and score JSONs. Run `research_cpu motion/residuals.py` with the summary output path vacant. The [joint diagnostic](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/residualsR0R1.json) checks every covariance block, including the same interior observations in all rules. Size differences are contrasts of those observations and add no independent tests. See [crossing limits](../formulas/phase-gap-endpoint-forecast.md).

[Research log](../../log/2026-12-27-X-heg-cross-motion-Codex.md)
