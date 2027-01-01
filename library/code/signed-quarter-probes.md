---
title: Audit translated endpoint scores with a signed directional stencil
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/1b560a5ded68b85c4cd8a11215e6f04a31cfd6ad/research/heg-periodic-fields/quarter33/axis_check.py
licence: Apache-2.0
models: HEG2D
formulas: signed-time-contributions, endpoint-kinetic-split, guided-translation-anchors
tests: 2575 locations on five C11 banks including high-influence rows. Signed score errors below 2e-7 µHa/e at .001 and .002. Six full trace probes on fresh banks.
experiments: Q-06
experiment_log: X-heg-quarter33
added: 2027-01-01, Codex
---

[weak.py](https://github.com/jjoshua2/open-problems/blob/1b560a5ded68b85c4cd8a11215e6f04a31cfd6ad/research/heg-periodic-fields/quarter33/weak.py) uses stored local energies and recomputed derivative costs and traces to infer the score part of the weak kinetic difference. Test this with the signed ratio of the full amplitude at both endpoints displaced along the normalized field gradient. Apply the fourth-order centered derivative to each signed amplitude ratio. Sum the derivatives and multiply by $K|\nabla H|$. The endpoints share a periodic translation-invariant log increment. Check nonzero gradient before normalizing and replay the full translation stream before indexing. The [cross-check](https://github.com/jjoshua2/open-problems/blob/1b560a5ded68b85c4cd8a11215e6f04a31cfd6ad/research/heg-periodic-fields/quarter33/axis.json) does not replace a full trace test or prove stationarity.
