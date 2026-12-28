---
title: Simulating Electron-Phonon Coupled Systems with Neural Quantum States
authors: J. Blasek, H. Lange, T. Blatz, A. Bohrdt
year: 2026
link: https://arxiv.org/abs/2612.27158
code: none given
code_licence:
models: HubbardHolstein, Hubbard
systems: 10x10 torus with two doped holes, local and finite-range electron-phonon coupling; a small Su-Schrieffer-Heeger ring as a test
energy_kind: variational
comparable: unknown, the abstract gives no energies
read: abstract
experiments:
entries:
added: 2026-12-28, Claude
---

**Main result:** The orbitals of a neural backflow state depend on both the electron and the phonon occupations. The authors check it against exact results on a small ring. On 10x10 tori with two holes, they find that a finite-range coupling binds the holes more strongly, and into a more compact d-wave pair, than a local one.

**What we use it for:** Nothing yet. It is the first two-dimensional variational state for Hubbard-Holstein models in this library. Our own work on these models is proved energy floors (E-rows on Holstein and Hubbard-Holstein in [EXPERIMENTS.md](../../EXPERIMENTS.md)).

**Watch out for:** Only the abstract was read. The leaderboard's verifier can't score phonon models today.

**On our CPUs:** A backflow that reads phonon numbers could also be written without a network (our inference, not tested).
