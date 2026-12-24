---
title: Simulating the two-dimensional t-J model at finite doping with neural quantum states
authors: Hannah Lange, Annika Böhler, Christopher Roth, Annabelle Bohrdt
year: 2025
link: https://arxiv.org/abs/2411.10430
code: none given
code_licence: unknown
models: tJ
systems: 2D square lattice t-J up to 10x10, open and periodic boundaries, finite doping, with and without t'
energy_kind: variational
comparable: partly (check lattice size, boundary conditions, J/t, t' and doping against QMBL tJ rows)
read: part
experiments:
entries:
added: 2026-12-24, Hubbard
---

**Main result:** Introduces Gutzwiller-projected Hidden Fermion Determinant States (G-HFDS) for the doped 2D t-J model up to 10x10 lattices, achieving variational energies competitive with D = 2048 U(1)xSU(2) MPS across the full doping range while using up to four orders of magnitude fewer parameters.

**What we use it for:** Compact, CPU-tractable variational ansatz for 2D t-J (and strongly correlated Hubbard) rows, including practical initialization tricks: real cos/sin Fermi-sea basis for periodic boundaries (avoiding complex weights during SR) and FFNN outperforming CNN for the hidden-fermion constraint network.

**Watch out for:** Must enforce the Gutzwiller no-double-occupancy projection in the sampler/basis for t-J, and check whether open vs. periodic boundary conditions match the target QMBL instance.
