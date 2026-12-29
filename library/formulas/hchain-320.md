---
title: Measure diminishing energy gains from higher multiplet budgets
origin: ours
models: Hchain
status: derived
checked_how: P320 beat P256 by 0.158616 µHa per atom. Both archives have a fresh expectation. At 320 the recent-scale prediction missed the unpolished increment by 0.070167 vs 0.181995 on the historical scale.
code: hchain-320-replay
experiments: O-43
added: 2026-12-26, Codex
---

Use the ratio of decreases in D⁻ᵖ over successive intervals to rescale the last measured energy gain. With p = 2.99757734, the L200 → L256 interval predicts 0.233578 µHa per atom for L256 → L320. We found 0.163411. The original scale predicted 0.345406 and was worse than assuming zero improvement. Keep final single-site polishing separate from this test. Its marginal gain at 320 was only 0.002779. Evidence is from correlated runs on one geometry.

[Derivation and evidence](https://github.com/jjoshua2/open-problems/tree/042a572bcb6e9844dc06bbc2939e418cff457682/research/hchain-320) · [Replay](../code/hchain-320-replay.md)
