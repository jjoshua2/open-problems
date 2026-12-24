---
title: Accurate neural quantum states for interacting lattice bosons
authors: Zakari Denis, Giuseppe Carleo
year: 2025
link: https://arxiv.org/abs/2404.07869
code: none noted
code_licence: 
models: Bose-Hubbard
systems: square 8x8 to 20x20 periodic, one boson per site
energy_kind: variational
comparable: no, there is no Bose-Hubbard cell in the list
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** A Jastrow factor whose occupation numbers are first changed by a small convolutional network, the boson version of backflow. With 6,681 parameters it agrees with projector Monte Carlo on 8x8: -1.544668(3) against -1.544669(8), and -0.53804(2) against -0.5375(4), in units of J per site at the weaker and stronger of two couplings. On 10x10 it is 3 to 6% below earlier network states.

**What we use it for:** The form of the state: a two-body Jastrow factor in dressed occupations. The same trick on spins would dress our Ising and other sign-free Jastrow states with few parameters.

**Watch out for:** Bosons without frustration have no sign problem, so quantum Monte Carlo is already exact here and a record would mean little. The accuracy does not say anything about fermions.

**Energies against the listed ones:** no cell matches.

**On our CPUs:** 6,681 parameters and one GPU. The size is within our reach. There is nothing to enter unless Bose-Hubbard cells are added.

**Read:** method, Table 1 and cost.
