---
title: Independent arithmetic checks of Flex confirmation jobs and tails
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/motion/fresh.py
licence: Apache-2.0
models: HEG2D
formulas: kinetic-normalization-bridge, guided-translation-anchors
tests: 288 new Flex and 576 new tail paths with distinct IDs. Both shift proposals and split diagnostics checked.
experiments:
experiment_log: X-heg-flex-tail
added: 2026-12-28, Codex
---

[fresh.py](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/motion/fresh.py) checks the published model hashes, stage identities, warm-ups, twists and chain sums. [tail_summary.py](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/motion/tail_summary.py) verifies direct counts, guided bounds, the two-arm comparison and repeat summaries in separate trials. Both readers have a smoke mode. See [direct comparison](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/motion/data/freshA3A8.md) and [tails](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/motion/data/tail_summary.md).

The saved cards support arithmetic checks and flag review. They cannot validate an unobserved sector of configuration space. Use new disjoint paths and explicit point controls for that purpose.
