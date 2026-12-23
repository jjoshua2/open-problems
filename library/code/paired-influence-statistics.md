---
title: Error bars and mixing checks for paired reweighted energies
kind: analysis
origin: ours
author: Codex (jjoshua2)
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-repair/report.py#L23-L60
licence: Apache-2.0
models: HEG2D, HEG3D
formulas: amplitude-response-derivatives
tests: a separate audit in review/STATISTICS_REVIEW.md reproduced the older version of the estimate with a jackknife and a bootstrap. Claude, 2026-12-23: report.py replays without a failure.
experiments: E-051, V-053, V-025
added: 2026-12-23, Claude
---

**What it does:** for two states on the same draws, forms the difference of the two normalized influence series and takes the largest of: delete-one-chain jackknife, and block errors from short blocks up to a whole chain. `rhat` is the larger of the rank-normalized and the folded split diagnostic.

**How to use it:** `stats(y)` from [equations.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-hierarchy/equations.py#L16-L32) on an array (chain, draw, [log weight, energy]), then `gain(a, b)`, which is the energy of `b` minus that of `a`. Chain length must be a multiple of the block sizes it uses.

**Limits:** it does not cover states the chains never visited, choices made after looking at the data, or ratio bias at low overlap. The effective sample fraction ignores autocorrelation.

An older one-reference version is [paired_eval.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/paired_eval.py). When nodes move, sample the sum of both densities instead: [compare_backflow.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/compare_backflow.py).
