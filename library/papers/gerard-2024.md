---
title: Transferable Neural Wavefunctions for Solids
authors: L. Gerard, M. Scherbela, H. Sutterud, W. M. C. Foulkes, P. Grohs
year: 2024
link: https://arxiv.org/abs/2405.07599
code: https://github.com/mdsunivie/deeperwin
code_licence:
models: Hchain
systems: periodic hydrogen chains, 4 to 38 atoms in the cell, several spacings and twists; graphene and LiH
energy_kind: variational
comparable: no: periodic with twist averaging, while the listed free-space chains are open
read: full
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** one network is trained on about 120 combinations of spacing, twist and size with 4 to 22 atoms, then moved to 32 and 38 atoms with only 2,000 further steps, roughly 50 times cheaper than starting anew. The infinite chain at 1.8 bohr comes out at -565.24(2) mHa per atom, 0.2 to 0.5 mHa below LR-DMC and DeepSolid. The metal-insulator point is at 1.35(5) bohr.

**What we use it for:** support for our single parameter set over all lengths, and two sampling tricks. They propose exchanges of opposite spins, which we already do. They also start half of the walkers in ferromagnetic domains, because starting all of them antiferromagnetic can trap the training. We start in both alternating patterns and could add domains at 1.0 bohr.

**Watch out for:** their transition point disagrees with the 1.70(5) of Motta et al. The inputs are localised Hartree-Fock orbitals, so the method is not free of a basis.

**Energies against the listed ones:** no cell matches.

**On our CPUs:** 50,000 steps on GPUs for the shared model. Only the short fine-tune on longer chains and the mixed spin starts are usable.
