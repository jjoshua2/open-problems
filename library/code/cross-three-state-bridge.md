---
title: Cross, Flex and a scalar control from two independent pinned banks
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/three.py
licence: Apache-2.0
models: HEG2D
formulas: three-state-signed-bridge, signed-projection-bridge, reweighted-energy-identity, bounded-translation-anchors
tests: Finite torus signed bridge and positive circle multiplier. Influence checked by perturbing chain mass. Same-model HMC checks gave zero paired gain. Eight Cross and Flex bank pairs were analyzed on 128/31.
experiments:
experiment_log: X-heg-cross-motion
added: 2026-12-27, Codex
---

**What it does**

[three.py](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/three.py#L36-L145) on `codex/heg-cross-motion` measures the joint spatial and scalar update Flex, and the scalar-only update Amp, relative to the same polarized Cross model. It extends the [earlier two-state comparison](signed-crystal-comparisons.md) with a [third ratio and its covariance](../formulas/three-state-signed-bridge.md). Only Cross and Flex need direct HMC banks. All three models must share the Fourier coefficients, basis and geometry. The shared translation-invariant log cancels from the density comparison. Restore its derivatives at both endpoints before taking the kinetic energy.

**How to use it**

Run from `research/heg-periodic-fields` with the day kernels, including the scalar and capped scalar versions, and the matching 128/31 banks and model JSONs.

~~~bash
source motion/env.sh
research_cpu motion/three.py --test
research_cpu motion/three.py --rep 0 1 --per 1024
~~~

[Run selection](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/three.py#L263-L322) pairs X3 with A0 and X4 with A1, separately for phases G and C and final twists 10 and 11. The recorded command selects 1,024 rows per chain per source from all eight pairs. X3 and X4 each have 8,192 rows per chain, A0 and A1 have 2,048. The default of 8,192 exceeds the shorter bank. For a subset use `--phase C --tw 0 --rep 0 --per 32`. A subset from the same banks is dependent on the larger comparison. See [run notes](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/three.md) for seed offsets and cache constraints.

**Limits**

The [signed quadrature](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/threeCheck.json) produced energies .6 and 1.84615. Dropping signs gave 1.48 and 2.68293. Separate identical-model [fluid](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/bridgeSameG.json) and [crystal](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/bridgeSameC.json) banks gave zero bridge gain. On the [fluid](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/threePoolGr01t01p1024.json) and [projected crystal](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/threePoolCr01t01p1024.json), Cross minus Flex was +.224 ± .009 and +.324 ± .021 µHa/e. The fluid had a balance flag on repetition 0, twist 10. The crystal had a time flag for paired minus own-bank gain on repetition 0, twist 11, and an Amp gain start flag on repetition 1, twist 10.

The [joint audit](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/flex_result.json) found overlap above .997, but crystal signed weight ESS fractions reached .589 and a relative weight exceeded 63. The direct Flex fluid minus crystal difference was −.502 ± .284. Its SE is much larger than either paired-gain SE. The [post-hoc indirect estimates](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/flex_result.md) reuse these gains and Flex chains. Keep them separate. Errors condition on the fitted models.

[Experiment X-heg-cross-motion](../../log/2026-12-27-X-heg-cross-motion-Codex.md).

**Independent repeat.** [Langevin instructions](https://github.com/jjoshua2/open-problems/blob/4824d50e5631b5b2ca9f292df0c36d0cb2386570/research/heg-periodic-fields/motion/three.md) extend the [code](https://github.com/jjoshua2/open-problems/blob/4824d50e5631b5b2ca9f292df0c36d0cb2386570/research/heg-periodic-fields/motion/three.py) and [bank checks](https://github.com/jjoshua2/open-problems/blob/4824d50e5631b5b2ca9f292df0c36d0cb2386570/research/heg-periodic-fields/motion/bridge.py) to disjoint X5 and A2. [Fluid](https://github.com/jjoshua2/open-problems/blob/4824d50e5631b5b2ca9f292df0c36d0cb2386570/research/heg-periodic-fields/motion/data/threePoolGr2t01p1024.json) and [crystal](https://github.com/jjoshua2/open-problems/blob/4824d50e5631b5b2ca9f292df0c36d0cb2386570/research/heg-periodic-fields/motion/data/threePoolCr2t01p1024.json) signed savings were .247 ± .016 and .267 ± .029 µHa/e. Both passed three chain and block errors. Both twists gave positive gains. The fluid had a kinetic flag at 11 and the crystal a kinetic time split at 10. [Direct A2](https://github.com/jjoshua2/open-problems/blob/4824d50e5631b5b2ca9f292df0c36d0cb2386570/research/heg-periodic-fields/motion/data/gap128r31A2.json) gave +.271 ± .522 for fluid minus crystal. The [shared-chain calculation](matched-bridge-deletions.md) uses the deletions to retain covariance. This repeat reuses X5 from the earlier indirect comparison.

**Sampler scale.** [stepcheck.py](https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/stepcheck.py) replays each original signed result before re-solving at both scales. [Results](https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/data/stepPool.json) give small minus large savings +.011 ± .033 for the fluid and −.122 ± .058 for the projected crystal. The latter is below two maximum block errors. Both scales favor the complete update. Treat the size of the crystal gain over the scalar with caution. These are splits of the same third repeat.
