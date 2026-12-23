---
title: Extreme competition between stripes and superconductivity in the hole-doped Hubbard model
authors: Ao Chen, Runze Chi, Johnnie Gray, Si-Jing Du, Garnet Kin-Lic Chan
year: 2026
link: https://arxiv.org/abs/2610.30321
code: https://github.com/ChenAo-Phys/NeuralHubbard
code_licence: MIT
models: Hubbard
systems: 4x16, 16x16 and 32x32 periodic, U=8, 1/8 holes, t'=0 and -0.2
energy_kind: variational
comparable: yes, per site in units of t on the same periodic cells the leaderboard lists
read: part
experiments: Q-13, N-04
entries: 32, 36
added: 2026-12-23, Claude
---

**Main result:** Periodic 16x16 at t'=0: paired-determinant backflow -0.75772(1), and -0.75878(2) with an 8-fold symmetry sum; Pfaffian backflow -0.75686(2) and -0.758130(6).

**What we use it for:** Starting weights for 8x24 and 8x32 (Q-13), and the size of a symmetry-sum gain (N-04).

**Watch out for:** The released code runs in single precision, and the verifier needs log psi repeatable to 1e-8.
