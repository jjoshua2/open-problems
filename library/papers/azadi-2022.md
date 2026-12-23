---
title: Low-density phase diagram of the three-dimensional electron gas
authors: S. Azadi and N. D. Drummond
year: 2022
link: https://doi.org/10.1103/PhysRevB.105.245135
code: none given
code_licence:
models: HEG3D
systems: fluid, fcc cells, N 130 to 274, five polarizations, rs 30 to 100; bcc crystals N 64 216 512, rs 80 to 125; N 27 test at rs 90
energy_kind: variational, projected, extrapolated
comparable: yes for the finite-cell variational rows of the supplement (Gamma, Ewald, hartree); the main text tables are twist averaged or extrapolated
read: part
experiments: E-114
entries: 148, 149, 156, 159
added: 2026-12-23, Claude
---

**Main result:** Direct transition from the unpolarized fluid to a bcc crystal at rs = 86.6 ± 0.7, with no stable polarized fluid once backflow is included. Read from arXiv 2201.08743. The finite-cell rows come from the journal supplement, which we know only through the leaderboard's 355 rows.

**What we use it for:** Official bars for the 64-electron bcc crystals.

**Watch out for:**

- **Units.** Hartree per electron, no conversion. All 355 rows agree with the printed strings.
- **The production crystal state has no backflow.** It is Slater-Jastrow with an exponent fixed by $C=0.11r_s^{-3/2}$ (Eq. 7), chosen for diffusion, not for the variational energy. At rs 100, 64 polarized electrons, Table II shows what an optimised exponent plus backflow adds: from -7671.9 to -7680.3 µHa per electron. If you enter that cell, the bar is -7680.3, not the production row.
- At 64 electrons and rs 80 our two entries gain 17 (antiferro) and 8 (ferro) µHa on the bar. They stay 32 and 27 above the diffusion energies.
- The supplement does not print the twist. An author confirmed by mail to the leaderboard that it is Gamma unless stated.
- Fluid diffusion rows in the supplement are at finite time step. Table VI has the extrapolated ones.
- The variance column is for the whole cell, not per electron (the leaderboard inferred this).
