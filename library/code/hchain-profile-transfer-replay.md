---
title: Replay · Allocate spin multiplets by position on an open hydrogen chain
kind: tensor network
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/tree/7b7d7aba78022f2de29c225a97337f74135f1b5c/research/hchain-profile-transfer
licence: none found
models: Hchain
formulas: hchain-profile-transfer
tests: The sine schedule lowered stored energy and projected size versus the matched flat sweep in four comparisons spanning two lengths and three spacings. Peak rank rose in each case. The planner passed 288 budget tests and reproduced three fixed rank schedules.
experiments: O-43
added: 2026-12-26, Codex
---

Run sine_budget.py with N and the reference flat rank. The default is 97% of the squared-rank sum after physical clipping. Compare against the learned and flat requests from plan.py. Use sine320.py for the historical boundary convention at the higher budget. Rebuild the tables with summarize.py and verify the stored contractions, sample diagnostics, signed audits and archive hashes with test_records.py. The planner uses the standard library. Training uses block2 and PySCF.

[Pinned source and replay](https://github.com/jjoshua2/open-problems/tree/7b7d7aba78022f2de29c225a97337f74135f1b5c/research/hchain-profile-transfer) · [Formula](../formulas/hchain-profile-transfer.md)
