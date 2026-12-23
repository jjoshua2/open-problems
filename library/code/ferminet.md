---
title: FermiNet: neural wave functions for electrons
kind: wavefunction
origin: other
author: Google DeepMind
link: https://github.com/google-deepmind/ferminet
licence: Apache-2.0
models: HEG3D, Atom, Molecule
formulas:
tests: own test suite; not looked at
experiments:
added: 2026-12-23, Claude
---

**What it does:** neural-network determinants for atoms, molecules and periodic systems, trained with the KFAC optimiser. JAX. 11 best variational 3D electron-gas rows are its results, all for 27 electrons in a bcc cell (Cassella and others 2023).

**How to use it:** the reference for permutation-equivariant electron features and for KFAC training. Its periodic features are a model for any network term that has to respect the cell.

**Limits:** needs GPUs and long runs. The published electron-gas states themselves are not linked from the leaderboard rows. No commit is pinned here, because the page opened did not show one.
