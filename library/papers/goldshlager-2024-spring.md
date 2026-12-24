---
title: A Kaczmarz-inspired approach to accelerate the optimization of neural network wavefunctions (SPRING)
authors: Gil Goldshlager, Nilin Abrahamsen, Lin Lin
year: 2024
link: https://arxiv.org/abs/2401.10190
code: http://github.com/jeffminlin/vmcnet
code_licence: not checked
models: atoms and molecules
systems: C, N, O atoms, N2 and CO
energy_kind: variational
comparable: no, molecules
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** SPRING keeps a decayed copy of the last step (factor 0.99) and corrects it only where it disagrees with the new samples. On the oxygen atom it reaches chemical accuracy after 40,000 steps. MinSR and KFAC do not reach it in 100,000, and MinSR with plain momentum needs 80,000. The cost per step is about that of MinSR.

**What we use it for:** The safest first cure for our diverging momentum. Plain momentum was unstable in this paper too once its factor went above 0.95, while SPRING ran well with every decay tested below 1.0. At exactly 1.0 it was unstable.

**Watch out for:** A later paper by Goldshlager, Hu and Lin ([2508.21022](https://arxiv.org/abs/2508.21022), read in part) shows that SPRING is an accelerated projection method. It proves this for problems with an exact solution. Its tests show a large gain for small batches that shrinks as batches grow. Our lattice runs use more samples than parameters, so expect less than the paper shows.

**Energies against the listed ones:** no cell matches.

**On our CPUs:** the change to an existing SR step is one extra matrix-vector product and one stored vector. Use a cap on the step length, as the paper does.

**Read:** method, algorithm and main results.
