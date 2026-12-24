---
title: Ground-state properties of the hydrogen chain: dimerization, insulator-to-metal transition, and magnetic phases
authors: M. Motta, C. Genovese, F. Ma, Z.-H. Cui, R. Sawaya, G. K.-L. Chan, N. Chepiga, P. Helms, C. Jiménez-Hoyos, A. J. Millis, U. Ray, E. Ronca, H. Shi, S. Sorella, E. M. Stoudenmire, S. R. White, S. Zhang
year: 2020
link: https://doi.org/10.1103/PhysRevX.10.031058 (arXiv:1911.01618)
code: none given
code_licence:
models: Hchain
systems: open and periodic hydrogen chains toward the infinite chain, 0.9 bohr and up
energy_kind: projected
comparable: no: this paper is about phases, and the finite-chain energies are in the 2017 benchmark
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** the chain turns from insulator to metal at 1.70(5) bohr. The cause is self-doping: a diffuse band of 2s and 2p character drops below the Fermi level and takes electrons from the 1s band. At 0.9 bohr the upper band is twofold degenerate, and its natural orbitals are about 5 bohr wide across the chain.

**What we use it for:** the physical picture for the 1.0 bohr rows. In the public benchmark data for 10 atoms at 1.0 bohr, LR-DMC with pairing nodes gives -4.424301(69) and with LDA nodes -4.420931(91), so the nodes alone are worth 3.4 mHa. For 30 atoms at 1.0 bohr, UHF is 17 to 42 mHa below RHF, although the two agree at 10 atoms. We infer that spin order appears in the outer band as the chain grows.

**Watch out for:** 2s and 2p occupations differ by less than 1 mHa per atom and depend on boundary, length and basis, so an optimiser can settle in the wrong one. DFT favours long ferromagnetic domains at 0.9 bohr. The transition point is disputed: Gerard et al. (2024) find 1.35(5).

**Energies against the listed ones:** no cell matches in this paper. The numbers above are total energies from the public data of the 2017 benchmark (github.com/simonsfoundation/hydrogen-benchmark-PRX). Per atom, LR-DMC with pairing nodes at 1.0 bohr is -0.442430; the listed value is -0.441499 and ours is -0.442072. LR-DMC is projected, not a wave function we could enter.

**On our CPUs:** nothing to run. The idea is a choice of starting orbitals: the 1s band plus outer orbitals of s and p shape about 5 bohr wide.

**Read:** transition and metallic-phase sections.
