---
title: Replay · Test spin-multiplet energy forecasts across chain lengths and spacings
kind: tensor network
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/tree/1b302290b5659e174f729fe060b370b1421c6920/research/hchain-transfer-14
licence: none found
models: Hchain
formulas: hchain-transfer-14
tests: Four prospective gains at R=1.4, MAE 0.042218 µHa per atom. Two reloaded singlets and 2048 direct samples.
experiments: O-43
added: 2026-12-26, Codex
---

Use `report.py` and `calibrate.py` for forecast errors and the retrospective correction. Run `verify_draws.py` on each extracted FINAL archive, then score independently using `run_cell.py`. The historical baselines are DMRG estimates. The sampled leaderboard is unchanged.

[Pinned source](https://github.com/jjoshua2/open-problems/tree/1b302290b5659e174f729fe060b370b1421c6920/research/hchain-transfer-14) · [Formula](../formulas/hchain-transfer-14.md)
