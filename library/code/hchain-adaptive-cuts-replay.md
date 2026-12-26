---
title: Replay · Spend spin multiplets where the discarded Schmidt weight is largest
kind: tensor network
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/tree/381c76093e6527cec7c0016fcc4420e0bb4aa5ba/research/hchain-256
licence: none found
models: Hchain
formulas: hchain-adaptive-cuts
tests: Two initial budget tests and an adjusted schedule on the same H102 source. After refitting and recompressing, the adjusted state saves 0.61% of coefficients and gains 2.387 µHa per atom.
experiments: O-43
added: 2026-12-26, Codex
---

Read COMPRESSION.md and replay `cuts.py`, `allocate.py`, `polish_cuts.py` and `reapply.py`. The normalized RA97 checkpoint and raw size profiles accompany the test. The easy cuts are concentrated near the ends.

[Pinned source](https://github.com/jjoshua2/open-problems/tree/381c76093e6527cec7c0016fcc4420e0bb4aa5ba/research/hchain-256) · [Formula](../formulas/hchain-adaptive-cuts.md)
