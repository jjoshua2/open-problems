---
title: Superconductivity in the t-t' Hubbard Model from Symmetry-Preserving Neural-Network Quantum States
authors: Riccardo Rende, Luciano Loris Viteritti, Antoine Georges
year: 2026
link: https://arxiv.org/abs/2608.12465
code: none found in the text
code_licence: 
models: Hubbard
systems: 12x12, 16x16, 20x20, 24x24 periodic square lattice, U = 8, t' = -0.2, 1/8 holes
energy_kind: variational
comparable: yes, it holds the listed values at 12x12 and 20x20
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** The paired determinant is built so that it is exactly translation invariant. The pair function between site i and site j is a sum of products of two local vectors, one per end, made by a transformer from the configuration. It is multiplied by a table that depends only on the separation and by an explicit exponential decay with distance. The state has about 500,000 parameters, is trained without any stripe pattern, and is projected onto the rotations and mirrors afterwards. Energies per site: 12x12 -0.74425(1), 16x16 -0.74411(1), 20x20 -0.74382(1), 24x24 -0.74397(1). A version allowed to break translations got stuck in different stripe patterns, depending on the random seed.

**What we use it for:** It is a compact recipe for a *configuration-dependent pair function*. Ours is a fixed pair function between conditioned orbitals. A cheap version (inference): multiply our pair function by one plus a short sum of products of local features at the two ends (doublon, hole, neighbouring spins), with a shared decay length. That adds perhaps tens of parameters. The first cell should be 12x12 at t' = -0.2, which we have not touched and where a uniform paired state is a sensible start. The d-wave seed in the paper only speeds up learning; it does not decide the final state.

**Watch out for:** Chen et al. (2610.30321) later reached clearly lower energies on the same model with stripes (for example -0.745833(22) at 12x12), so the uniform state is not the lowest one at this size. I read the main text and the methods, not every appendix.

**Energies against the listed ones:** 12x12, t' = -0.2: -0.74425(1), which is the listed value. 20x20: -0.74382(1), also the listed value. 24x24: -0.74397(1) against -0.74585(1) listed, 0.0019 above. 16x16: -0.74411(1) against -0.7466(38) listed, 0.0025 above and inside the listed error.

**On our CPUs:** 8 transformer layers, 12,288 samples, about 7,000 H200 GPU-hours in total and 2,000 of them for 24x24. We can use the form of the pair function as an idea, not the state.
