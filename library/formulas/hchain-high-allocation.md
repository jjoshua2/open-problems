---
title: Carry a smaller multiplet allocation into a larger training sweep
origin: ours
models: Hchain
status: derived
checked_how: Both direct pairs and both refitted pairs favored adaptive allocation at lower total storage and higher peak. G320 beat the extra flat sweep by 0.030731 µHa per atom with 1.42% fewer projected coefficients and peak 375.
code: hchain-high-allocation-replay
experiments: O-43
added: 2026-12-26, Codex
---

Choose the next complete Schmidt multiplet by weight divided by 2r+1, spending 97% of the flat squared-rank sum. On the same cell, the 200-target profile derived from P256 was still useful during training at the P320 storage scale. Multiply by 1.597, round down and retain the outer two ranks on each end. This lowers energy relative to both P320 and the matched continuation. The maximum rises from 320 to 375. If that is infeasible, A320 trades 0.000735 µHa per atom for 9.00% fewer projected entries at a peak of 320.

[Derivation and evidence](https://github.com/jjoshua2/open-problems/tree/042a572bcb6e9844dc06bbc2939e418cff457682/research/hchain-320) · [Replay](../code/hchain-high-allocation-replay.md)
