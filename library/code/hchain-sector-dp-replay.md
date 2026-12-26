---
title: Replay · Price a spin multiplet by its neighbors and plan all cut ranks together
kind: tensor network
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/tree/042a572bcb6e9844dc06bbc2939e418cff457682/research/hchain-320
licence: none found
models: Hchain
formulas: hchain-sector-dp
tests: All 1,734 site costs and 1,717 marginal checks passed for 17 layouts. Small enumerations checked 600 penalized minima and 120 constrained optima. The first two predictions missed equal realized storage.
experiments: O-43
added: 2026-12-26, Codex
---

Run test_dp.py, then replay the C schedules from the source states and check them with sector_cost.py. C200 and C256 used 1,746 and 2,236 more entries than the greedy states. C320 targets 99% of measured F320 size and beats its energy by 0.024351 µHa per atom. ALLOCATION.md records which schedules were exploratory.

[Pinned source](https://github.com/jjoshua2/open-problems/tree/042a572bcb6e9844dc06bbc2939e418cff457682/research/hchain-320) · [Formula](../formulas/hchain-sector-dp.md)
