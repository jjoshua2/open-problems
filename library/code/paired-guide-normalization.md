---
title: Two-law kinetic bridge and common-measure path diagnosis
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/nodal.py
licence: Apache-2.0
models: HEG2D
formulas: kinetic-normalization-bridge, nodal-surface-probability, kinetic-guide-distribution
tests: Long Refit64, Refit128 and Flex128 pairs, synthetic controls and a conditional crystal shift repeat in 2026-12.
experiments:
experiment_log: X-heg-flex-tail
added: 2026-12-28, Codex
---

Read [direct and guide banks](fresh-nodal-tail-pairs.md) in their native order. [nodal.py](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/nodal.py) matches seed and path identity, solves the normalizer, and reports kinetic, lag, block and chain diagnostics. [Tail audit](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/motion/tail_summary.py) can also reduce the compact reports without access to the large banks.

[overlap.py](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/overlap.py) checks path differences on the common measure and repeats translations within each crystal draw. Account for shared samples. A large sampler discrepancy survived conditioning in the first comparison but missed replication on the second. [Report](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/results.md). The direct kinetic residual alone can have divergent variance.
