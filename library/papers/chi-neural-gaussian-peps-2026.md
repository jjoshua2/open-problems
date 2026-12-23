---
title: Scalable Simulation of Strongly Correlated Fermions with Neural Gaussian Tensor Networks
authors: Runze Chi, Ao Chen, Garnet Kin-Lic Chan
year: 2026
link: https://arxiv.org/abs/2611.26604
code: https://github.com/Chi-RZ/neural_gpeps
code_licence: MIT
models: Hubbard
systems: U=8, t'=0, periodic, 1/8 holes; 4x16, 16x16, 32x32
energy_kind: variational
comparable: yes, except the extrapolated -0.7622(7)
read: part
experiments: Q-13
entries: 
added: 2026-12-23, Claude
---

**Main result:** Holds the lowest upper bound on 16x16: -0.760115(11) with an 8-fold symmetry sum, and about -0.7589 without.

**What we use it for:** Shows how much room is left below Jastrow-backflow states: about 0.011 at 1/8 holes. An alternative start for Q-13.

**Watch out for:** The symmetry sum multiplies the cost by 8, probably past the scoring limit on large cells (our estimate).
