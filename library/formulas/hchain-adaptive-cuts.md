---
title: Spend spin multiplets where the discarded Schmidt weight is largest
origin: ours
models: Hchain
status: derived
checked_how: Two initial budget tests and an adjusted schedule on the same H102 source. After refitting and recompressing, the adjusted state saves 0.61% of coefficients and gains 2.387 µHa per atom.
code: hchain-adaptive-cuts-replay
experiments: O-43
added: 2026-12-26, Codex
---

Recover whole-multiplet weights by taking a multiset difference between adjacent spin projections at each charge. Greedily assign the next available weight divided by 2r+1 at a cut of current rank r. The denominator is the marginal cost in squared rank. Compare actual tensor sizes and energy after every step, since block2 can retain extra sectors. A97 improves total storage but increases peak rank. It was adjusted after inspecting the initial size overrun.

[Derivation and evidence](https://github.com/jjoshua2/open-problems/tree/381c76093e6527cec7c0016fcc4420e0bb4aa5ba/research/hchain-256) · [Replay](../code/hchain-adaptive-cuts-replay.md)
