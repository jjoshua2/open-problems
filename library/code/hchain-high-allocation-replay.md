---
title: Replay · Carry a smaller multiplet allocation into a larger training sweep
kind: tensor network
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/tree/042a572bcb6e9844dc06bbc2939e418cff457682/research/hchain-320
licence: none found
models: Hchain
formulas: hchain-high-allocation
tests: Both direct pairs and both refitted pairs favored adaptive allocation at lower total storage and higher peak. G320 beat the extra flat sweep by 0.030731 µHa per atom with 1.42% fewer projected coefficients and peak 375.
experiments: O-43
added: 2026-12-26, Codex
---

Compare the F and A tags in allocation.csv, then their H prefixes after matched refits. transfer.py takes the P320 rank file and b200/caps.csv. Run both U320 and G320 starting at P320 and compare normalized stored energies. Verify actual peak, projected storage and site bytes separately.

[Pinned source](https://github.com/jjoshua2/open-problems/tree/042a572bcb6e9844dc06bbc2939e418cff457682/research/hchain-320) · [Formula](../formulas/hchain-high-allocation.md)
