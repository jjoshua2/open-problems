---
title: Variational benchmarks for quantum many-body problems
authors: Dian Wu and others
year: 2024
link: https://doi.org/10.1126/science.adg9774
code: https://github.com/varbench/methods
code_licence: Apache-2.0
models: Hubbard, J1J2, Heisenberg, Impurity, TFIsing, tJ
systems: many; here 6x48 at U=8 and 1/12, 1/8 and 1/6 holes, and 16x16 at 1/8 holes
energy_kind: variational
comparable: yes for the variational rows; the fixed-node rows are projected
read: part
experiments: Q-10
entries: 28, 29, 30, 31
added: 2026-12-23, Claude
---

**Main result:** On 6x48 at 1/12 holes a stripe of period 8 with Jastrow and backflow gives -0.67269(3), and fixed-node projection of it -0.67820(3). A uniform paired state gives -0.66615(4).

**What we use it for:** The closest upper bound to our 8x48 cell. Q-10 reproduces it first, from the published input files.

**Watch out for:** Our numbers come from the leaderboard's copy of the VarBench rows and the run scripts, not from the paper's text.
