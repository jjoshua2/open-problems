---
title: Allocate spin multiplets by position on an open hydrogen chain
origin: ours
models: Hchain
status: derived
checked_how: The sine schedule lowered stored energy and projected size versus the matched flat sweep in four comparisons spanning two lengths and three spacings. Peak rank rose in each case.
code: hchain-profile-transfer-replay
experiments: O-43
added: 2026-12-26, Codex
---

Use the square root of sin(πi/N) for the shape of the multiplet count at cut i in an open chain of N sites. Ignore rounding and boundary clipping and the scale for squared-rank budget B is √(B tan(π/(2N))). For actual requests, fix the edges, set a peak limit if needed and search for the largest feasible scale in steps of 0.001. This is an empirical allocation rule inspired by the measured one-bohr profile. The scale follows from the finite sine sum.

The matched gains at target 200 were 0.019522 and 0.050738 µHa per atom for H70 and H102 at 1.4 bohr, and 0.003794 for H70 at 1.8. At the P320 scale the sine profile gained 0.031158 over the matching flat continuation before polishing, peaking at 379. Measure both actual storage and peak. A hard peak limit changes the experiment.

[Method and measurements](https://github.com/jjoshua2/open-problems/tree/7b7d7aba78022f2de29c225a97337f74135f1b5c/research/hchain-profile-transfer) · [Replay](../code/hchain-profile-transfer-replay.md)
