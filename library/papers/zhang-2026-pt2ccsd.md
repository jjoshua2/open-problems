---
title: Size extensive auxiliary-field quantum Monte Carlo with perturbative coupled cluster trial wavefunction
authors: Yichi Zhang, Mahajan, Damour, Sharma
year: 2026
link: https://arxiv.org/abs/2605.11257
code: github.com/zh-yichi (authors repository), and TROT at github.com/ankit76
code_licence: 
models: HEG3D and molecules
systems: sc cell of 14 electrons, rs 2 and 5
energy_kind: projected
comparable: as reference only
read: part
experiments: 
entries: 
added: 2026-12-24, Claude
---

**Main result:** A coupled-cluster guide, used to low order, improves the projection method and keeps it size-extensive. In the 14-electron gas the basis-limit correlation energy is −0.444(1) Ha at rs 2, equal to the exact value. At rs 5 it is −0.289(1), while the exact method they compare with gives −0.306(1).

**What we use it for:** It sets the limit of this family as a source of references. Projection with a coupled-cluster guide is good to about 0.1 mHa per electron at rs 2 and misses about 1.2 mHa per electron at rs 5. Above rs 3 our references should come from our own 14-electron states and from diffusion Monte Carlo.

**Watch out for:** The energies are not upper bounds. The rs 3 limit is our reading between two measured densities.

**Energies against the listed ones:** No useful comparison. Our own 14-electron states are already closer to the exact energy at rs 5 (−0.079932 against −0.080030(59) Ha per electron).

**On our CPUs:** We use only the numbers.

**Read:** electron gas section.
