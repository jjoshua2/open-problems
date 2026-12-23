---
title: Pareto Frontier of Neural Quantum States: Scalable, Affordable, and Accurate Convolutional Backflow for Strongly Correlated Lattice Fermions
authors: Yuntian Gu and others
year: 2026
link: https://arxiv.org/abs/2604.25775
code: https://github.com/bytedance/laqx
code_licence: MIT
models: Hubbard
systems: 4x16, 16x16, 16x32 and 32x32, U=8, 1/8 holes
energy_kind: variational
comparable: yes, except the rows marked GFMC, which are projected
read: part
experiments: Q-11, Q-13
entries: 
added: 2026-12-23, Claude
---

**Main result:** Periodic 16x16: -0.7529 for the single-layer network (SCALE) and -0.7573 for the 16-layer one (ACE). SCALE allows low-rank updates; ACE does not. One SCALE step takes about 11 s on 512 sites, against 120 s for ACE.

**What we use it for:** Ranks SCALE below propagator backflow for the same purpose.

**Watch out for:** Training takes 50,000 steps. GPU type and total hours are not given.
