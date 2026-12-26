---
title: Test spin-multiplet energy forecasts across chain lengths and spacings
origin: ours
models: Hchain
status: derived
checked_how: Four prospective gains at R=1.4, MAE 0.042218 µHa per atom. Two reloaded singlets and 2048 direct samples.
code: hchain-transfer-14-replay
experiments: O-43
added: 2026-12-26, Codex
---

Retain the exponent rule and set its scale and exponent from the target cell's two cheap sweeps. Score each stored MPS against the tighter operator. At D160 and D200 this beat fixed cubic and quartic controls on both cells. All gains were overpredicted. Updating only the scale using D121 and D160 slightly worsened the D200 increment test. The observed 160-to-200 gains across three cells were about 71% to 77% of the frozen increments. Treat the ratio as exploratory.

[Derivation and evidence](https://github.com/jjoshua2/open-problems/tree/1b302290b5659e174f729fe060b370b1421c6920/research/hchain-transfer-14) · [Replay](../code/hchain-transfer-14-replay.md)
