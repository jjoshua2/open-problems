---
title: Benchmark quantum Monte Carlo calculations of the ground-state kinetic, interaction and total energy of the three-dimensional electron gas
authors: I. G. Gurtubay, R. Gaudoin and J. M. Pitarke
year: 2010
link: https://doi.org/10.1088/0953-8984/22/6/065501
code: none given
code_licence:
models: HEG3D
systems: unpolarized, N 54 102 178 226, Gamma, rs 2 (Table 1)
energy_kind: projected, variational, extrapolated
comparable: only the column marked Ewald (Slater-Jastrow diffusion); the variational columns use another interaction
read: part
experiments:
entries: 90, 126, 127, 128
added: 2026-12-23, Claude
---

**Main result:** Variational and diffusion energies at rs 2 with and without backflow, at four sizes, and an extrapolation. Backflow lowers the diffusion energy by about 1.1 to 1.5 mHa per electron. Read from arXiv 1001.5002.

**What we use it for:** The only published energies for four of our fcc cells at rs 2. The leaderboard lists the Ewald diffusion values: 4260, 810, 8920 and 2020 µHa per electron for N = 54, 102, 178 and 226.

**Watch out for:**

- **"No value listed" does not mean the paper has no variational energy.** Table 1 prints variational energies for the same cells, but with the model periodic Coulomb interaction. In the diffusion columns that choice moves the energy by 0.4 to 2.7 mHa, so those rows cannot serve as a bar.
- The Ewald column has plane-wave nodes only. A good backflow state can go below it, as PRs 126, 127 and 128 nominally do, all within one standard error.
- PR 90 (N = 54) is a Hartree-Fock determinant at 40913 µHa, about 37 mHa above the diffusion value. Any Jastrow state beats it.
- The cell is face-centred cubic at the Gamma point, as the leaderboard labels it.
