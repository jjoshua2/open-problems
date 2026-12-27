---
title: Compare ordinary, guided and locally mobile Refit chains near nodes
kind: sampler
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/mobile.py
licence: Apache-2.0
models: HEG2D
formulas: direct-nodal-mobility, kinetic-guide-distribution, nodal-energy-partition
tests: Checked reversals, distinct seeds and chain digests, and compared tail probabilities at 64/31 on both final twists.
experiments:
experiment_log: X-heg-cross-motion
added: 2026-12-27, Codex
---

**What it does**

[refitguide.py](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/refitguide.py#L29-L135) compares Refit fluid banks R0 and R1 with a [gradient guide](../formulas/kinetic-guide-distribution.md). [mobile.py](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/mobile.py#L22-L94) adds an independent [two-move direct sampler](../formulas/direct-nodal-mobility.md). Separate accepted entries and exits at each proposal from runs of high gradients in the saved chain. Runs touching either time boundary may be censored.

**How to use it**

In a disposable checkout of `codex/heg-cross-motion` from `research/heg-periodic-fields`, with the frozen Refit models, libraries and R0/R1 banks and manifests, run

~~~bash
source motion/env.sh
research_cpu motion/refitguide.py --cell 64 31 --rep 21 22 --count 4096
research_cpu motion/mobile.py --cell 64 31 --rep 0 1 --count 4096
~~~

Each new sampler uses 12 chains per repetition per final twist (10 and 11). Use `--cached` for existing matching banks. Keep assertions enabled for the [provenance checks](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/mobile.py#L145-L204).

**Limits**

[Equal-twist results](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/data/mobile64r31b0_1x4096.json#L3224-L3723) give estimated probabilities of $q>30N$ in parts per million of $135±41$ ordinary, $342±26$ guide after reweighting, and $295±42$ mobile. The mobile minus ordinary difference was $160±59$, mobile minus guide $-47±50$ with chain errors. This post-hoc test suggests sensitivity to mobility. Occupancy alone cannot validate kinetic balance or the energy.

[Experiment X-heg-cross-motion](../../log/2026-12-27-X-heg-cross-motion-Codex.md).

**Second size, same protocol.** At [128/31](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/data/mobile128r31b0_1x4096.json), observed entries into the high-gradient region rose from five in 393,216 original draws to 37 in 196,608 mobile draws. Longest observed runs were 27 and four. Mobile and guide probability estimates are $(2.59±.50)10^{-4}$ and $(2.47±.26)10^{-4}$. The change in direct energy was −.089 ± .196 µHa/e. Sparse visits make the improvement in entries per second imprecise.

**The 64/31 confirmation missed the criterion.** [Mobile seeds 2 and 3](https://github.com/jjoshua2/open-problems/blob/be7458f0e65d96ad9b4aafc1e652e09c4e69fe79/research/heg-periodic-fields/motion/data/mobile64r31b2_3x4096.json) gave 37 entries and 46 visits, longest run two. The physical tail probability was 234 ± 43 ppm. Compared with the same guide, the difference of −108 ± 51 ppm was outside two errors. The difference in energy was −.638 ± .277 µHa/e. Both comparisons reuse the guide from the earlier study. See [analysis and next test](https://github.com/jjoshua2/open-problems/blob/be7458f0e65d96ad9b4aafc1e652e09c4e69fe79/research/heg-periodic-fields/motion/kinetic-results.md). Use the same Mobile command with `--rep 2 3`.
