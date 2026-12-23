---
title: Holstein polaron
authors: J. Bonca, S. A. Trugman, I. Batistic
year: 1999
link: https://doi.org/10.1103/PhysRevB.60.1633 (read as https://arxiv.org/abs/cond-mat/9812252)
code: none given
code_licence:
models: Holstein
systems: one electron on an infinite chain; also quotes 16-site and 32-site results
energy_kind: variational, exact
comparable: yes: total energy with t=1 and no zero-point term; the infinite-chain value equals the 32-site one to 11 digits at w=1, g=1
read: part
experiments: E-140
entries:
added: 2026-12-23, Claude
---

**Main result:** build the basis by applying the off-diagonal part of $H$ again and again to the bare electron with momentum $k$. The energy converges fast with the number of applications, and the chain is infinite from the start. Table I lists -2.469684723933 at $g=\omega=1$ and -2.998828186867 at $g=\sqrt2$.

**What we use it for:** the method behind our `holstein1.py`, which reproduces both numbers on a 32-site ring with 0.18 and 1.5 million states.

**Watch out for:**
- The method is easy at weak and medium coupling. At small phonon frequency and strong coupling the basis grows fast, and our runs limit the range of the phonon cloud. See [mahajan-2025](mahajan-2025.md) for a check of that limit.
- Two weaker variational values that the leaderboard lists for the same cells come from other papers: Global-Local (-2.46931, Romero, Brown and Lindenberg 1998) and a two-polaron superposition (-2.46962, Cataudella, De Filippis and Iadonisi 2000).
