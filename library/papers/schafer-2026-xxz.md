---
title: Hexagonal Ground States of Spin-1/2 XXZ Pyrochlore Antiferromagnets: Implications for Cerium-based Dipolar-Octupolar Pyrochlores
authors: R. Schäfer, I. Hagymási, R. R. P. Singh, M. J. P. Gingras, J. Reuther
year: 2026
link: https://arxiv.org/abs/2612.15644
code: DanceQ and SyTen were used; no script checked
code_licence: unknown
models: Heisenberg
systems: pyrochlore XXZ model, mostly the XX point, periodic 384 sites
energy_kind: variational
comparable: no: other couplings (XX point) and a 384-site cell that is not listed
read: part
experiments: 
entries:
added: 2026-12-24, Claude
---

**Main result:** DMRG with 10,000 states at 384 sites finds the hexagon crystal at the XX point, and the authors argue that it persists to the Heisenberg point. The dressed hexagon state with one parameter lies below that DMRG energy.

**What we use it for:** a warning about DMRG in three dimensions: even at bond dimension 10,000 it loses to a one-number state, so large pyrochlore cells are safe from DMRG for now (our reading). At 64 sites, where the crystal doesn't fit, they still see strong resonating hexagons, so local hexagon resonance is worth having in a pair state even where the crystal is impossible.

**Watch out for:** the DMRG path was drawn along the hexagons, which favours that pattern. The energies are for the XX model and must not be compared with ours.

**Energies against the listed ones:** no cell matches.

**On our CPUs:** not usable directly.

**Read:** main text; the supplement is not in the file I read.
