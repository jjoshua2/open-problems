---
title: Matched signed kinetic contrasts with chain deletions and fixed blocks
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/bd7ff96c2f40a7e5d33a2522f63b221058fb26d4/research/heg-periodic-fields/matched33/drift.py
licence: Apache-2.0
models: HEG2D
formulas: endpoint-kinetic-split, angular-amplitude-midpoint, guided-translation-anchors
tests: Three independent 128 batches at rs33, each phase and final twist. Recovered full signed ratios, chain and 512-block errors and old short C splits. Per-endpoint gradient and trace checks passed. Uniform-start energy drift needs more data.
experiments: Q-06
experiment_log: X-heg-three128
added: 2027-01-01, Codex
---

Use the [replay](https://github.com/jjoshua2/open-problems/blob/bd7ff96c2f40a7e5d33a2522f63b221058fb26d4/research/heg-periodic-fields/matched33/replay.md) after the [direct sampler](direct-shared-angular.md). For both denominators store sums in contiguous 512-cycle windows per chain. Evaluate the full ratios, then delete each chain from numerator and denominator together. Pair time differences by chain and delete independently within start strata. A deletion affects one batch, phase and twist. Preserve its coefficient when propagating the shift to the final mean. A reused historical comparator carries its full error once. Keep all negative weights.

[Results](https://github.com/jjoshua2/open-problems/blob/bd7ff96c2f40a7e5d33a2522f63b221058fb26d4/research/heg-periodic-fields/matched33/README.md). A time warning within one start class can be invisible to the test on all chains. The auxiliary independent-block estimate does not account for serial dependence across boundaries. Report it beside the chain result and original multi-width sweep. Replaying the same trajectories with different weights gives a correlated diagnostic.
