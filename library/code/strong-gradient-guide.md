---
title: Change gradient guide strength without changing the bare HMC kick
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/ca7bade0200810ac3be072fa60d91bef381dbb7e/research/heg-periodic-fields/pulse33/strong.py
licence: Apache-2.0
models: HEG2D
formulas: guided-translation-anchors, endpoint-kinetic-split, stratified-signed-chain-errors
tests: 524288 draws, two twists and phases at 128 and rs33. Explicit final-point gradient weights to 9e-17, three-anchor reconstruction to 4e-14, 12 signed endpoint stencil checks, fresh and prior gaps consistent.
experiments: Q-06
experiment_log: X-heg-strong33
added: 2027-01-01, Codex
---

[prepare_strong.py](https://github.com/jjoshua2/open-problems/blob/ca7bade0200810ac3be072fa60d91bef381dbb7e/research/heg-periodic-fields/pulse33/prepare_strong.py) isolates three source files and verifies ten changed guide denominators. In both path implementations include the factor 1 plus the squared norm of the bare log gradient divided by N. In the translated crystal divide by the corresponding conditional guide average over the three anchors. The proposal kick can retain the old norm taper because the kick depends only on position. Keep the Metropolis test exact.

[Instructions and limitations](https://github.com/jjoshua2/open-problems/blob/ca7bade0200810ac3be072fa60d91bef381dbb7e/research/heg-periodic-fields/pulse33/README.md) · [Experiment](../../log/2027-01-01-X-heg-strong33-Codex.md). A different chain length requires changing both the reduction shape and the global row index for generated shifts. Use the full draw count when regenerating the shifts.
