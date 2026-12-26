---
title: Finite hydrogen binding with uncut dipoles and mixed quadrupoles
origin: ours
models: Hchain
status: derived
checked_how: Two independent finite replays and matching monomial and Laguerre residual endpoints for two angular channels.
code: hchain-full-dispersion-replay
experiments: 
added: 2026-12-26, Codex
---

Use the whole 1s tail and bound the signed exchange remainder by a permanent. If the direct shifted numerator is at most V, the direct norm squared is Z and numerator and norm errors are at most Y and X, respectively, then E₀ ≤ −N/2 + (V+Y)/(Z+X) when V+Y < 0 and Z > X. The ten finite checks cover 2 through 10 atoms in even steps at 10 and 15 bohr. A separate block argument controls growing chains at large separations.

[Derivation and implementation](https://github.com/jjoshua2/open-problems/tree/69ff30254e78645141d828371207480878bf0ba0/research/hchain-full-dispersion) · [Replay notes](../code/hchain-full-dispersion-replay.md)
