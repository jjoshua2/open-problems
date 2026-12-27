---
title: Test quarter-step predictions against a signed Fourier transfer and its reversal
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/mirror.py
licence: Apache-2.0
models: HEG2D
formulas: mirror-transfer-step, fourier-increment-transfer, reweighted-energy-identity, stratified-signed-chain-errors
tests: All eight cells reproduced the previous signed changes, product rule and paired block checks. R1 quarter steps tested R0 predictions across seven targets.
experiments:
experiment_log: X-heg-cross-motion
added: 2026-12-27, Codex
---

**What it does**

[mirror.py](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/mirror.py#L51-L165) on `codex/heg-cross-motion` uses two basis evaluations per Refit chain for the parent D, full [transfer](matched-fourier-refits.md), reverse direction and quarter step. Check archived D and Transfer chain sums, paired estimates, splits and blocks. Recompute the [Taylor coefficients](../formulas/mirror-transfer-step.md) in every chain deletion. Lag and block errors use their influence functions. The [summary](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/mirror.py#L242-L324) freezes R0 Taylor and finite-step predictions for comparison to R1 quarter-step gains. The seven-target means exclude source 128/31.

**How to use it**

From `research/heg-periodic-fields` with all eight transfer reports, models, archived R0/R1 and bounded shift banks and native density libraries, run

~~~bash
source motion/env.sh
research_cpu motion/mirror.py freeze
research_cpu motion/mirror.py score
~~~

Use `all` for both, or `freeze --cell 64 30` to build one cache first. [Cache checks](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/mirror.py#L175-L210) cover sources, library and transfer report hashes. Keep the underlying archives fixed because a cache hit skips bank reads. Existing summaries must match byte for byte. The [design estimate](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/mirror.md) is 28–35 minutes on four CPU threads and about 1 GiB RAM.

**Limits**

The observed full-step R1 results motivated this post-hoc test. Scoring estimates conditional on fitted states reuse existing chains. The [conventional 64/30 failure](crystal-outlier-replay.md) affects aggregates that include it. Bounded shifts share configurations. Confirm any proposed update on fresh direct samples.

[Experiment X-heg-cross-motion](../../log/2026-12-27-X-heg-cross-motion-Codex.md).

**Result.** In the [bounded seven-target average](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/data/mirrorR0R1.json) both signs lost. The positive even costs of .2131 and .1774 µHa/e in gas and crystal dwarf the odd costs of −.0141 and +.0038. The quarter steps on R1 lost .0103 ± .0011 and .0110 ± .0010. The small-step prediction survived this test. The source direction failed to improve the other targets as a group.
