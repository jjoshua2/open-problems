---
title: Alternating spin supports for fixed-spacing hydrogen binding
origin: ours
models: Hchain
status: derived
checked_how: Twelve blocks at R = 10 and 15 passed the moment recursion and a separate Poisson-tail evaluation
code: hchain-spin-support-replay
experiments: 
added: 2026-12-26, Codex
---

Use radius R for the spherical base on alternating spins and R/2 for each dipole. For s-to-s charges the screened potential is nonnegative and zero at every other nucleus. Its interaction with another neutral site is nonpositive. Keep the exact dipole and quadrupole terms. The full expression, angular contractions, cutoffs and block cost are in the proof.

[Derivation, inputs, prior work and results](https://github.com/jjoshua2/open-problems/tree/aaa7a053ae7fd2d29294c77ce70920a92644d5b4/research/hchain-spin-support) · [Replay](../code/hchain-spin-support-replay.md)

A fixed-spacing upper relative to separated neutral atoms does not decide dissociation into other fragments. All five R=10 comparisons favor the earlier trials.
