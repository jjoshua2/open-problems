---
title: Momentum Stability and Adaptive Control in Stochastic Reconfiguration
authors: Y. Wang, X. Liu
year: 2026
link: https://arxiv.org/abs/2604.18357
code: none given
code_licence:
models: TFIsing
systems: spin chains and lattices; C, N, O, LiH, N2 and CO, free space
energy_kind: variational
comparable: no: no hydrogen chain or sheet
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** the SPRING optimiser, which we use, can diverge as its momentum approaches 1, because error builds up in directions the samples do not see. The authors set the momentum at each step from the sample matrix and match the best hand-tuned value without tuning.

**What we use it for:** a small change to our trainer in place of the fixed momentum of 0.95. With T the sample-by-sample matrix, a = tr(T)^2 / tr(T^2) its effective rank, r its numerical rank, and b the overlap (Frobenius norm) of the leading eigenvectors of successive steps, the rule is momentum = 1 - (1 - sqrt(b / sqrt(min(ceil a, ceil a_previous)))) x (1 - (a/r)^(1/4)).

**Watch out for:** their proof covers fixed momentum only, not the adaptive rule. Tests used FermiNet with 1,000 walkers. The effective rank there was 20 to 30; ours, with 10 geometries in a batch, may behave differently because the geometries change between steps.

**Energies against the listed ones:** no cell matches.

**On our CPUs:** the extra cost is one eigendecomposition of the sample matrix, which is small. They used one RTX 4090. Fully usable.

**For the gas trainer:** it runs with momentum 0, because larger values caused runaways. The eigenvector overlap compares sample i of this step with sample i of the last one, so it means something only if the walkers continue from step to step (our inference). The method is meant for many more parameters than samples. Our gas states have about 3,300 parameters and 4,096 samples, so there is less to fill in.
