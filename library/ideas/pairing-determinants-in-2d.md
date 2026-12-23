---
title: Pairing determinants, like-spin Pfaffians and a pair flow at 26 electrons
state: works
models: HEG2D
formulas: singlet-pairing-determinant-2d, extra-pairing-channels-and-triplet-pfaffian, four-step-gaussian-flow-backflow
code: pairing-and-flow-state-2d, gated-angular-upgrade-states
carries_to: Hubbard, tJ, HEG3D
carry_tried: partly
experiments: E-095, V-070, E-096, E-092
added: 2026-12-23, Claude
---

**The idea:** one determinant of pair functions contains the usual product of two Slater determinants and can move its zeros. Add more channels as small corrections to the first, like-spin pairs through a Pfaffian, and a short flow of the coordinates before everything.

**Where it stands:** each step lowered the 26-electron cell at $r_s=30$, and the flow is the best documented step (E-096, unpaired comparison). The pairing determinant alone has no clean measurement (E-095). 1 of 8 compressed starts stayed trapped in [#42](https://github.com/quantum-many-body-leaderboard/open-problems/pull/42), so its safety is not settled. The fitted channel weights are large and cancel, which points to fewer channels.

**Not tried yet**
- The flow alone on the plain base state. It has only 12 numbers, and it may explain most of the gain.
- The same state at $r_s=20$ and at 42 electrons (C-03 in the backlog).
- Dropping channels one by one, on the same samples.
- Its comparison with [moved nodes at the same cell](moving-the-nodes-of-small-cells.md), which use far fewer numbers.

**Other problems** (partly tested, the rest is our inference): Our t-J state is a pairing determinant. For Hubbard, use the stripe determinant as the main channel and add d-wave pairs as a small correction, with like-spin pairs through a Pfaffian.
