---
title: Forecast the energy gain from additional spin multiplets
origin: ours
models: Hchain
status: derived
checked_how: Eight historical jobs and a prospective 132, 160, 200 comparison at N=102 R=1. All three errors below 1 µHa per atom.
code: hchain-102-multiplets-replay
experiments: O-43
added: 2026-12-26, Codex
---

Use two cheaper runs with the same Hamiltonian approximation at D and 2D. For per-atom energies e and positive maximum discarded weights w, set p = log₂(w(D)/w(2D)). Estimate the excess at budget B as [e(D)−e(2D)] × (D/B)ᵖ / (1−2⁻ᵖ). Subtract two such predictions to estimate a gain. Require decreasing energies and discarded weights. This is a limited-range heuristic. It overpredicted the gains on all three larger states. Compare against stored-state contractions on a tight operator.

[Derivation and implementation](https://github.com/jjoshua2/open-problems/tree/1222ffc022df72ea07090f8c586ebab8c482ac12/research/hchain-102-multiplets) · [Replay notes](../code/hchain-102-multiplets-replay.md)
