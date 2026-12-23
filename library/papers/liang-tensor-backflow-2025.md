---
title: Investigating the Fermi-Hubbard model by the tensor-backflow method
authors: Liang
year: 2025
link: https://arxiv.org/abs/2507.01856
code: none given
code_licence: 
models: Hubbard
systems: 8x16, 8x24, 8x32 and 16x16 periodic, U=8, 1/8 holes; others with t', open edges or other U
energy_kind: variational
comparable: yes, per site in units of t on the same periodic cells the leaderboard lists
read: part
experiments: Q-13, O-39, N-05
entries: 
added: 2026-12-23, Claude
---

**Main result:** With one Lanczos step: -0.7568 (8x16), -0.7546 (8x24), -0.7547 (8x32), -0.7552 (16x16). Without it they are 0.0039 to 0.0046 higher.

**What we use it for:** The values to beat on 8x24 and 8x32 (Q-13), and the size of a Lanczos gain on 8-wide cells.

**Watch out for:** No error bars. The Lanczos gain is large partly because the starting state is weaker.
