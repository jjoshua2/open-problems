---
title: Spin-adapted neural-network backflow for symmetry-preserving simulations of strongly correlated electrons
authors: Y. Li, Z. Wu, B. Zhang, W.-H. Fang, Z. Li
year: 2026
link: https://arxiv.org/abs/2604.06841
code: none given
code_licence:
models: Hchain
systems: 12-atom chain at 4.0 bohr in STO-3G; 50-atom chain at 2.0 bohr in STO-6G; iron-sulphur clusters
energy_kind: variational
comparable: partly: the 50-atom chain is a listed cell, but it is compared only with DMRG
read: full
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** backflow orbitals depend on which spatial orbitals are occupied, and a fixed spin function supplies the exact total spin. The spin function is compressed to a few products, 10 instead of 26 for the 50-atom chain. It reaches chemical accuracy with fewer parameters than ordinary neural backflow.

**What we use it for:** a way to fix total spin cheaply if a run settles in a mixed-spin state. We do not need it now: the total spin of our free-space states was within 0.03 of zero, and our matrix-product states already have exact spin symmetry.

**Watch out for:** it works with occupations in a basis. A free-space version would need separate work.

**Energies against the listed ones:** no cell is beaten; the 50-atom result lies above DMRG.

**On our CPUs:** 5,000 steps with 4,096 walkers. Small enough in parameters, but it offers no gain on our cells.
