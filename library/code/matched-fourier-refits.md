---
title: Matched two-force Fourier optimization and transfer to local parents
kind: optimizer
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/refit.py
licence: Apache-2.0
models: HEG2D
formulas: off-diagonal-force-products, fourier-increment-transfer, bounded-translation-anchors, crystal-density-mesh, reweighted-energy-identity
tests: Both 128/31 fits checked values, derivatives and two-force symmetry. The source identity passed. R0/R1 reweighting showed losses versus D and local Refit on every transfer target in both phases.
experiments:
experiment_log: X-heg-cross-motion
added: 2026-12-27, Codex
---

On `codex/heg-cross-motion`, [refit.py](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/refit.py#L147-L246) applies the [independent-force score](../formulas/off-diagonal-force-products.md) to the [D grid](triangular-cap-grid.md). This is a different calibration from [Cross](projected-density-response.md). T and U supply 184,320 force draws in total per phase over the two twists. V separately supplies 576 metric points. The crystal uses [bounded signed shifts](../formulas/bounded-translation-anchors.md). Only the diagonal preconditioner uses absolute weights. Raise the normalized ridge from .05 by the negative part of the smallest eigenvalue. Use zero step for a nonpositive cross score or gradient price. Limit the step to one and the log-change spread to .15.

From the HEG research root with D models, historical T/U/V banks, T/U crystal shifts and compiled [dependencies](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/refit.md), run `bash motion/refits.sh` in a disposable checkout with the new model and diagnostic output paths vacant. This fits 128/31, freezes transfers, then fits the other targets. At 128/31 the [fluid](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/mxG128r31Refit.json) and [crystal](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/mxC128r31Refit.json) step fractions were .820 and .743. These are training decisions. Equal new draw counts leave the earlier training histories unequal.

With independent direct Refit batches and both shift laws available, source `motion/env.sh` and run `research_cpu motion/transfer_motion.py test --cell 64 30 --stage R0 R1`. [Point checks](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/transfer_motion.py#L200-L244) compare the product rule on translated draws. [Scoring](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/transfer_motion.py#L245-L338) reports D minus Refit, D minus Transfer and Transfer minus Refit in µHa/e. Use the signed denominator separately for each candidate and preserve paired differences. These changes leave nodes fixed. New spatial parameters require fresh sampling or a two-sided comparison.

[R0/R1](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/panelR0R1.md) used 6,291,456 fresh direct draws across the eight cells. At the source, D minus Refit gave +.3251 ± .0100 for the fluid and +.2292 ± .0072 for the projected crystal. Transfer reproduced Refit exactly there. At the other seven cells the mean Transfer minus Refit was **+.3972 ± .0040** and **+.2967 ± .0050** µHa/e respectively. D and Transfer used signed ratios on the direct Refit banks, conditional on the fitted models. These are paired chain errors. The ordinary crystal result retains the failed 64/30 overlap. The bounded proposal also favored the local step at all seven targets.

Use the [compact reduction](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/replay.md) with the archived scores to check the panel without sampling. Direct sampling and shifts took 43,216 s on four CPU threads, versus 284 s for the refits and 1,670 s for transfer scoring. The peak reported per process was 520 MiB.

[Research log](../../log/2026-12-27-X-heg-cross-motion-Codex.md)
