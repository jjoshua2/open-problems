---
title: Train and re-contract H102 singlets and draw configurations from the stored state
kind: tensor network
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/tree/1222ffc022df72ea07090f8c586ebab8c482ac12/research/hchain-102-multiplets
licence: none found
models: Hchain
formulas: hchain-102-multiplets
tests: Eight historical jobs and a prospective 132, 160, 200 comparison at N=102 R=1. All three errors below 1 µHa per atom.
experiments: O-43
added: 2026-12-26, Codex
---

Use `forecast.py` and `report.py` for the historical and prospective comparisons. The archived P200 checkpoint reloads in block2. `spin_check.py` checks norm and total spin after projection, and `born.py` draws directly from suffix norms and rechecks probabilities by reverse contraction. See the pinned source for the environment, digest and replay commands. Research only.

[Pinned source](https://github.com/jjoshua2/open-problems/tree/1222ffc022df72ea07090f8c586ebab8c482ac12/research/hchain-102-multiplets) · [Formula](../formulas/hchain-102-multiplets.md)
