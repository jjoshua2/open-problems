---
title: Fit and verify charge triangle shape amplitudes outside an existing kinetic span
kind: optimizer
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/05ecf7c7b858751c777d5cd610466705bbd211f9/research/heg-periodic-fields/shape33/train_shape.py
licence: Apache-2.0
models: HEG2D
formulas: projected-shape-triangles, reweighted-energy-identity, off-diagonal-force-products, endpoint-kinetic-split
tests: Independent integer enumeration and derivative tests at 64 and 128. Eight production banks at 128. Two near-node stencils missed strict tolerances and are retained in the replay.
experiments: Q-06
experiment_log: X-heg-shape33
added: 2027-01-01, Codex
---

[mesh33.py](https://github.com/jjoshua2/open-problems/blob/05ecf7c7b858751c777d5cd610466705bbd211f9/research/heg-periodic-fields/shape33/mesh33.py) assembles the sorted terms to reuse the fixed-weight complex reciprocal kernel. Use [geometry_test.py](https://github.com/jjoshua2/open-problems/blob/05ecf7c7b858751c777d5cd610466705bbd211f9/research/heg-periodic-fields/shape33/geometry_test.py) for boundary and multiplicity checks. [Training and verification](https://github.com/jjoshua2/open-problems/blob/05ecf7c7b858751c777d5cd610466705bbd211f9/research/heg-periodic-fields/shape33/replay.md) require matching input digests, independent streams and separate direct sampling after validation.

The [failed absolute check](https://github.com/jjoshua2/open-problems/blob/05ecf7c7b858751c777d5cd610466705bbd211f9/research/heg-periodic-fields/shape33/stop.txt) is deliberate regression evidence. Use [the replay audit](https://github.com/jjoshua2/open-problems/blob/05ecf7c7b858751c777d5cd610466705bbd211f9/research/heg-periodic-fields/shape33/resume_shape.py) with both an arithmetic scale and the estimator weight. Never silently drop an influential row. [Research log](../../log/2027-01-01-X-heg-shape33-Codex.md)
