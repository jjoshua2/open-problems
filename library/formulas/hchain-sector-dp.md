---
title: Price a spin multiplet by its neighbors and plan all cut ranks together
origin: ours
models: Hchain
status: derived
checked_how: All 1,734 site costs and 1,717 marginal checks passed for 17 layouts. Small enumerations checked 600 penalized minima and 120 constrained optima. The first two predictions missed equal realized storage.
code: hchain-sector-dp-replay
experiments: O-43
added: 2026-12-26, Codex
---

At a site between adjacent cuts, each charge-compatible pair of multiplets of doubled spin s and t contributes min(s,t)+1 projected entries per allowed physical spin choice. Two cumulative sums price all prefixes. Minimize the sum of omitted cut weights and a penalty times this adjacent cost by dynamic programming. Subtract the penalty times the target for a dual bound on the planning loss only. The sectors can change during truncation. A 1% reserve against the realized flat size kept 98.93% of the P256 → P320 gain while removing 11.40% of the source entries in a follow-up test.

[Derivation and evidence](https://github.com/jjoshua2/open-problems/tree/042a572bcb6e9844dc06bbc2939e418cff457682/research/hchain-320) · [Replay](../code/hchain-sector-dp-replay.md)
