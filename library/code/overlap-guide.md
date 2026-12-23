---
title: Choose a sampling distribution that overlaps several target states
kind: sampler
origin: ours
author: jjoshua2 with AI agents
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/arc_overlap.py
licence: Apache-2.0
models: HEG2D
formulas: guided-sampling-variance
tests: fresh weight fractions .433, .633, .346 against forecasts .390, .650, .390 (arc/balance.md); not rerun here
experiments: E-167, E-168
added: 2026-12-23, Claude
---

**What it does:** Tilts the sampled density with eight charge shells (and a factor outside the displacement cap) so that long-flow or refitted states can be reweighted. The fit is convex. [arc_balance.py equilibrium](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/arc_balance.py#L5-L32) minimizes the worst case over two targets.

**How to use it:** With $x$ the log shift of the present guide, $a$ that of the target (half the log Jacobian included) and $b$ the candidate, minimize $\log\sum e^{2(b-x)}+\log\sum e^{2(2a-b-x)}-2\log\sum e^{2(a-x)}$ over old configurations. The forecast weight fraction is $e^{-\min}$. Then subtract $2b$ from every log weight. Run from the study folder: `source env.sh`, then `bash compile.sh` (g++, numba, JAX with x64). It imports helpers from sibling study folders, so take the whole branch, not one file.

**Limits:** The forecast cannot see regions the old sample never visited. A guide fitted for one target can ruin another: fit for all the states you will compare. Weight fraction is not autocorrelation.
