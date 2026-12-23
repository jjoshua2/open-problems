---
title: Radial distribution function in a diffusion Monte Carlo simulation of a fermion fluid between the ideal gas and the jellium model
authors: R. Fantoni
year: 2013
link: https://arxiv.org/abs/1304.7298
code: none given
code_licence:
models: HEG3D
systems: N 66 unpolarized, simple cubic, rs 1 2 5 10 (Tables II and III)
energy_kind: projected
comparable: partly: same cell and Ewald energy, but diffusion with Slater-Jastrow nodes
read: part
experiments:
entries: 99, 120, 140, 145
added: 2026-12-23, Claude
---

**Main result:** A methods paper on pair distribution functions. Its time-step and population tests happen to give diffusion energies for 66 electrons.

**What we use it for:** Projected values for four cells where we have entries. In µHa per electron: 572895 ± 35 (rs 1), -2080 ± 40 (rs 2), -76676 ± 2 (rs 5), -53728 ± 4 (rs 10), from Table II after halving.

**Watch out for:**

- **Units.** Rydberg per electron.
- Table II extrapolates in time step at 600 walkers. Table III extrapolates in walkers at one time step. Neither does both. At rs 1 and 2 they differ by 150 and 60 µHa per electron.
- PR 99 (rs 5) is 189 ± 98 µHa above the diffusion value. PRs 120, 140 and 145 are below it by 536 ± 308, 45 ± 15 and 859 ± 187. That is possible because these nodes have no backflow.
