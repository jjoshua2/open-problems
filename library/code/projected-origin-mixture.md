---
title: Guide normalization and three kinetic tests with a signed translation sum
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/mixture.py
licence: Apache-2.0
models: HEG2D
formulas: weak-kinetic-amplitude, origin-marginal-bridge
tests: Signed discrete control, root derivatives and all-anchor checks in 32 production jobs.
experiments: Q-06
experiment_log: X-heg-range-direct
added: 2026-12-29, Codex
---

[Audit](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/inspect12.py) reconstructs the original translation RNG stream and compares the marginalized weight to conditioning only on the sampled anchor. [Bridge](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/mixture.py) retains the normalization derivative in block influences and refits it on deletion. Use equal direct and guided masses. A guide that is merely similar to the state must retain its original score at each possible anchor. [Warnings](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/direct.md) include an unresolved guided-fluid kinetic start split.
