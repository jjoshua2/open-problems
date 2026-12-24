---
title: High-accuracy variational Monte Carlo for frustrated magnets with deep neural networks
authors: C. Roth, A. Szabó, A. H. MacDonald
year: 2023
link: https://arxiv.org/abs/2211.07749
code: NetKet
code_licence: unknown
models: J1J2, Heisenberg
systems: triangular, periodic, 36, 108 and 144 sites at J2 = 0 and 1/8; also square J1-J2
energy_kind: variational
comparable: yes: these are the listed values at 108 sites and at 144 sites with J2 = 0.125
read: part
experiments: 
entries:
added: 2026-12-24, Claude
---

**Main result:** symmetric convolutional networks plus one Lanczos step hold the listed 108-site triangular values and the 144-site one at J2 = 1/8. The Lanczos step still gains 0.0009 to 0.0012 on these good states.

**What we use it for:** it shows where a local-energy step still pays on a network state: 0.0009 at 108 sites and 0.0012 at 144. If we ever get a good network state from someone, our factor on top is a direct test. For projected states with Lanczos steps at J2 = 1/8 it quotes -0.512503(3) at 36 and -0.510558(5) at 144 sites.

**Watch out for:** their states are not pure singlets: total spin squared is about 0.13 at 108 sites with J2 = 0 and 0.21 at J2 = 1/8, so a spin projection would still gain something. The 'exact' column at 108 and 144 sites is an interpolation.

**Energies against the listed ones:** 

| Cell | Theirs | Listed | Difference |
|---|---:|---:|---:|
| triangular 108, J2 = 0 | -0.55315(3) | -0.55315 | 0 (same entry) |
| triangular 108, J2 = 0.125 | -0.51268(9) | -0.51268 | 0 |
| triangular 144, J2 = 0.125 | -0.51218(9) | -0.51218 | 0 |

**On our CPUs:** the 108-site run at J2 = 0 took 4 days, those at J2 = 1/8 took 12 days, on GPUs. Too slow for us.

**Read:** triangular energy section, training details and Table III.
