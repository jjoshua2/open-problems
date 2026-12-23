---
title: Neural network ansatz for periodic wave functions and the homogeneous electron gas
authors: M. Wilson, S. Moroni, M. Holzmann, N. Gao, F. Wudarski, T. Vegge and A. Bhowmik
year: 2023
link: https://doi.org/10.1103/PhysRevB.107.235139
code: none found
code_licence:
models: HEG3D
systems: simple cubic; N 7 and 19 polarized, N 14 unpolarized, rs 1 to 100 (Table III)
energy_kind: variational, projected
comparable: yes in convention after halving; 14 electrons at rs 20, 50 and 100, none at our densities
read: part
experiments:
entries:
added: 2026-12-23, Claude
---

**Main result:** WAP-net, a periodic network with separate streams for equal and opposite spins, compared with an iterated-backflow state from the same authors. The network is lower in most cases, always so at 14 electrons. Read from arXiv 2202.04622.

**What we use it for:** A second source for the 14-electron cube and a direct comparison of iterated backflow with a network.

**Watch out for:**

- **Rydberg per electron**, unlike the other neural papers.
- The network is ahead of iterated backflow by about 0.2 mHa per electron at rs 1.
- The arXiv title starts with "Wave function Ansatz (but Periodic) Networks".
- Against [pescia-2024](pescia-2024.md) at 14 electrons: higher at rs 10, 20 and 50, equal within error at rs 100.
- At 19 polarized electrons and rs 100 iterated backflow gives a lower variational energy than the network.
