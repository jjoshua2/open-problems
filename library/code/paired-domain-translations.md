---
title: Remeasure a pinned crystal bank with paired domain translations
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/cosets.py
licence: Apache-2.0
models: HEG2D
formulas: paired-domain-translations, translation-projected-energy
tests: Q-06 signed translation and spin raising checks in day/domains.py, first-batch coset exchange residual below 2e-12 in the four 128-electron remeasurements
experiments: Q-06
added: 2026-12-23, Codex
---

**What it does.** The [paired estimator](../formulas/paired-domain-translations.md) extends the [translation projection](translation-projection.md) to collinear spin domains on a triangular lattice. It uses a single nonidentity representative per configuration, three anchors at each of two charge registries and a 95% wrapped Gaussian plus 5% uniform shift proposal. Scaled signed amplitudes share one maximum log magnitude. The output keeps signed norm and energy numerator separately.

**How to use it.** On branch `codex/heg-q06` at the pinned revision, work from `research/heg-periodic-fields/`. With the compiled evaluator and saved fits `singlet64` and `twinS`, [day/walls.sh](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/walls.sh) generates six pinned domain banks. Once these exist run `bash day/reproject.sh` to reproduce the Philox seed order. The script writes `day/data/paired_*.json` and `work/day/paired_*.npz`. The latter contains coordinates and rows of norm and numerator by chain. Use a ratio of sums and delete whole chains for uncertainty. The diagonal estimate omits cross terms. The old and new estimates reuse the same configurations.

**Limits.** At $N=128$, $r_s=32$, each bank had 24,576 draws. The signed weight fraction was about 73% at period four ([10](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/data/paired_domainQ10.json), [11](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/data/paired_domainQ11.json)). For period 32 it rose from 0.258% to 2.04% at [10](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/data/paired_domainL10.json) and from 0.180% to 1.64% at [11](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/data/paired_domainL11.json). About one fifth of these weights were negative. Autocorrelation can further reduce precision. Check denominators on every subsample. The exchange check covers arithmetic symmetry only. An independent small-cell sum over all representatives would test normalization.
