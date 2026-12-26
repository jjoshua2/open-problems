---
title: Length holdouts and compression errors in STO-6G hydrogen chains
origin: ours
models: Hchain
status: derived
checked_how: Eight archived long-chain comparisons plus missing-row, duplicate, zero-error and mismatched-training checks
code: hchain-length-holdout-replay
experiments: O-43
added: 2026-12-26, Codex
---

For atom count N, fit the energy per atom a + b/N + c/N² through 30, 50 and either 10 or 22 atoms at fixed spacing. For 70 and 102 atoms, split sample minus prediction into three signed differences. Use sample minus compact DMRG, compact minus largest DMRG and largest DMRG minus prediction.

[Derivation, inputs, prior work and results](https://github.com/jjoshua2/open-problems/tree/7ee4fa998b3271dc16e3765e2f398b9a480ee8fb/research/hchain-length-holdout) · [Replay](../code/hchain-length-holdout-replay.md)

The equal average is exploratory. Common lengths within a spacing are related and the DMRG references have truncation and rounding error.
