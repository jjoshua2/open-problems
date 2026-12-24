---
title: "Leg-Tied Tensor Network States: Entanglement Beyond Virtual Bonds"
authors: Shuoyi Hu, Bing Gu
year: 2026
link: https://arxiv.org/abs/2609.30101
code: none found in the parts we read
code_licence:
models: J1J2, TFIsing
systems: 6x6 J1-J2 (the parts we read do not state the edges) with J2 from 0 to 1; Ising 3x3x3 to 9x3x3 with open edges
energy_kind: variational
comparable: no: energies are only plotted and no t-J or listed cell is treated
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** A matrix product state whose tensors also look at the occupation of a few other sites, such as the neighbor in the next row. On 6x6 J1-J2 this state with bond dimension 4 has a lower energy than an ordinary one with bond dimension 32, with 7% of its parameters. It is optimised without sampling, by sweeps like DMRG.

**Energies against the listed ones:** no cell matches.

**What we use it for:** the idea of taking correlations across the short direction off the virtual bond. For t-J that would be spin and hole correlations between neighboring rows. With bond dimension 1 the state is an ordinary Jastrow-type product. So a simple version is a matrix product state times a neighbor Jastrow factor, optimised by sampling (our idea).

**On our CPUs:** Only as an idea. There is no fermion version and no spin-symmetric one. The largest matrix product state compared had bond dimension 32, while our t-J states need 1,000 multiplets. The gain at large bond dimension is unknown and will be far smaller.

**Watch out for:**

- The cost of exact contraction grows quickly with the number of tied sites that cross a cut.
- The verifier can't contract such a state as a matrix product state. It would have to be scored by sampling from its amplitude.
