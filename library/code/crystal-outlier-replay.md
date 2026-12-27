---
title: Replay one signed crystal shift with Philox and a CPU oracle
kind: verifier
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/outlier.py
licence: Apache-2.0
models: HEG2D
formulas: translation-weight-leverage, bounded-translation-anchors, translation-projected-energy
tests: R1 64/30 twist 11 extreme row matched the stored components, weight bound and independent CPU Torch oracle.
experiments:
experiment_log: X-heg-cross-motion
added: 2026-12-27, Codex
---

**What it does**

[outlier.py](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/outlier.py#L25-L108) on `codex/heg-cross-motion` restores the original Philox call order including every masked replacement by drawing arrays of the full bank length. Replay the largest absolute weight and the largest absolute centered energy influence if different. Check the three signed amplitudes, endpoint kinetic and gradient product, potential invariance and [weight factors](../formulas/translation-weight-leverage.md). The [CPU oracle](triangular-cross-oracle.md) is a separate implementation.

**How to use it**

From `research/heg-periodic-fields` in a disposable copy with the original day bank, model, native libraries and CPU Torch, run

~~~bash
source motion/env.sh
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1
research_cpu motion/outlier.py mxC64r30R111
~~~

The result path is replaced on replay. Option `--no-oracle` writes a separate native-only report. An available bounded bank gives its own shift replay. A second proposal evaluated on the original geometry is only a density comparison.

**Limits**

The [64/30 R1 twist 11 row](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/data/outlier_mxC64r30R111.json) had relative weight about −6411 with factors 0.990, 0.988 and 0.995 and 99.5% of the job's squared weight. The weight ESS fraction was 0.00238. Omitting it would increase that crystal job by 14.595 µHa/e and decrease the R0/R1 equal-twist fluid minus crystal gap by 3.649 µHa/e. Keep the observation. These post-hoc sensitivities neither correct the estimator nor measure its error.

[Experiment X-heg-cross-motion](../../log/2026-12-27-X-heg-cross-motion-Codex.md).
