---
title: Sample a projected crystal with the complete three-anchor gradient guide
kind: sampler
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/crystalguide.py
licence: Apache-2.0
models: HEG2D
formulas: guided-translation-anchors, bounded-translation-anchors, signed-kinetic-controls, kinetic-guide-distribution, stratified-signed-chain-errors
tests: Signed torus quadrature and negative controls. Four 128/31 jobs checked conditional weights, pinned and projected balance and full score restoration. Both twists also passed primitive translation sign checks.
experiments:
experiment_log: X-heg-cross-motion
added: 2026-12-27, Codex
---

**What it does**

[crystalguide.py](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/crystalguide.py#L62-L194) on `codex/heg-cross-motion` samples the gradient-tilted pinned law of the frozen polarized Cross crystal. It combines the [earlier HMC guide](triangular-kinetic-checks.md) and [signed shift proposal](triangular-projection-checks.md). It restores a shared Fourier gradient at all three anchors, then estimates energy and balance with both the sampled-anchor correction and its [conditional expectation](../formulas/guided-translation-anchors.md). It compares them with joint chain deletions.

**How to use it**

Use `research/heg-periodic-fields` with the day native kernels built and [the model](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/day/data/guide31CCross.json) present.

~~~bash
source motion/env.sh
research_cpu motion/crystalguide.py --test
research_cpu motion/crystalguide.py --rep 0 1 --count 8192
nice -n 19 python3 motion/cmcheck.py
~~~

The [runner](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/crystalguide.py#L196-L283) checks complete cached runs. The labeled archives under `work/motion` have a dedicated layout. They cannot be read as ordinary pinned day banks. The [run note](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/crystalguide.md) gives seed offsets and details of the audit.

**Limits**

The [two-twist mean](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/crystalGuide0_1.json) was −30956.180 ± .108 µHa/e. Conditioning changed the paired estimate by +.005 ± .010. Projected balance was +.22 ± 1.93, including −3.46 ± .33 from the endpoint tail with maximum squared score above $30N$. Each part uses the entire signed normalization. The signed tail mass need not be a probability. The [quadrature test](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/crystalGuideTest.json) catches lost signs, omitted midpoint derivatives and missing guide factors. A zero at a retained anchor requires unnormalized derivatives, which this implementation does not provide.

[cmcheck.py](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/cmcheck.py) replays the shifts and measures a separate center-of-mass kinetic identity. The [projected values](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/cmcheck.json) were −.020 ± .023 and −.043 ± .023 µHa/e at twists 10 and 11. The common Fourier terms drop out of the sum of electron gradients by translation invariance. The same cancellation cannot be used for individual scores. The [fluid 11–12](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/summary_guide11_12_crystalGuide0_1.json) and [fluid 13–14](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/summary_guide13_14_crystalGuide0_1.json) comparisons reuse these same crystal chains and must be treated as correlated.

[Experiment X-heg-cross-motion](../../log/2026-12-27-X-heg-cross-motion-Codex.md).
