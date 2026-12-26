---
title: Reset the multiplet forecast from the latest measured gain
origin: ours
models: Hchain
status: derived
checked_how: The one-bohr H102 run at 256 multiplets gained 0.524843 µHa per atom from L200. Absolute errors were 0.025559 after the reset and 0.251274 before it.
code: hchain-256-replay
experiments: O-43
added: 2026-12-26, Codex
---

From the last two budgets A and B with A < B, multiply their observed energy drop by (1−(B/C)ᵖ)/((B/A)ᵖ−1) to forecast the drop to C > B. Keep p from the cheaper discarded-weight calculation. This helped for the 200 to 256 step at one bohr. It slightly worsened the 160 to 200 step on both chains at 1.4 bohr. Treat it as a local forecast. It cannot give a variational bound.

[Derivation and evidence](https://github.com/jjoshua2/open-problems/tree/381c76093e6527cec7c0016fcc4420e0bb4aa5ba/research/hchain-256) · [Replay](../code/hchain-256-replay.md)
