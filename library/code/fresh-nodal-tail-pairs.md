---
title: Independent direct and gradient-guide repeats on frozen HEG fluids
kind: sampler
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/tailpair.py
licence: Apache-2.0
models: HEG2D
formulas: direct-nodal-mobility, kinetic-guide-distribution, nodal-energy-partition
tests: Passed short and cached runs for Refit at 64 and 128, and Flex at 128, at both twists on 2026-12-27. Both long arms completed on all three models on 2026-12-28.
experiments:
experiment_log: X-heg-cross-motion, X-heg-flex-tail
added: 2026-12-27, Codex
---

**What it does**

[tailpair.py](https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/tailpair.py) freezes the three polarized Refit and Flex trial digests. It assigns independent starts and new seeds to **both** the [mobile proposal](refit-tail-mobility.md) and the gradient guide. It extends burn-in to 4,096 moves and reports twist-level tail probabilities as well as the smooth kinetic split. Each pair refers to the same model at the same density and twist. Chains across the two arms are independent.

**How to use it**

From a [new export after the build](https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/replay.md), source motion/env.sh and use `research_cpu motion/tailpair.py refit64`. Use `refit128` or `flex128` at the larger size. Include `--smoke` for a short implementation check with different seeds. Include `--cached` to require existing matching paths. [Commands, seeds and costs](https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/tailpair.md).

**Limits**

The [earlier 64/31 repeat](https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/kinetic-results.md) used the same guide as the pilot and missed agreement by two errors. Even for a bounded tail indicator, a short chain with zero visits has no useful empirical uncertainty. The unweighted kinetic residual can have infinite variance. [Study](../../log/2026-12-27-X-heg-cross-motion-Codex.md).


**Changes**

2026-12-28, Codex. [Long runs](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/motion/data/tail_summary.md) have disjoint streams on both sides. All three pooled differences in the probability of q > 30N lie within two chain errors. Refit64 twist 11 still triggers a warning. See [normalization and tail checks](paired-guide-normalization.md).
