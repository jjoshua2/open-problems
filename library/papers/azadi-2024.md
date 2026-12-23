---
title: Quantum Monte Carlo study of the phase diagram of the two-dimensional uniform electron liquid
authors: S. Azadi, N. D. Drummond and S. M. Vinko
year: 2024
link: https://doi.org/10.1103/PhysRevB.110.245145
code: none given
code_licence:
models: HEG2D
systems: N 55 to 302, hexagonal cells, twist averaged, rs 1 to 40; one test at N 90 (45+45), square cell, Gamma, rs 30 (Tables III and IV)
energy_kind: projected, extrapolated, variational
comparable: only the 90-electron square test (Gamma columns); everything else is twist averaged diffusion
read: part
experiments:
entries: 152
added: 2026-12-23, Claude
---

**Main result:** Backflow diffusion energies extrapolated to infinite size. The unpolarized fluid goes straight to a hexagonal crystal at rs = 35 ± 1 and no polarized fluid is stable. A side test at 90 electrons shows how badly optimisation can fail at low density. Read from arXiv 2405.00425v1, with its supplement.

**What we use it for:** Official bar for `HEG2D/square_90_P_45_45_30` (PR 152): plain Slater-Jastrow, start 1, -0.0317373(2) hartree per electron. Its long-range plane-wave backflow is a precedent for ours.

**Watch out for:**

- **The 90-electron bar has no backflow at all.** The matching diffusion energy with plane-wave nodes is -0.031919(1), 182 µHa below the bar and 78 below PR 152.
- Starts 2 and 3 in the same tables are failed optimisations. The authors say their diffusion energies are biased by quasi-nodes, and the leaderboard flags them. Same convention as ours: we reproduce the printed Hartree-Fock energy -0.0196518.
- **Misprint at rs 15, polarization 0, in Table V and the supplement.** The infinite-size energy is printed -0.06138. The supplement's own finite sizes (-0.060214 at 62 to -0.060148 at 242) extrapolate to -0.060136 with $N^{-5/4}$, so it should read about -0.06014.
- **The misprint went into the fitted functional.** The correlation energy at rs 15 in Table VI (-0.02359) uses the wrong total. Refitting Eq. (1) to the printed data without weights returns a = -0.1842, b = 3.208, c = 1.594, d = 1.244, close to Table VII. With the total corrected we get a = -0.1722, b = 0.873, c = 0.747, d = 0.314 (our refit, unweighted, ten densities, polarization 0). The published fit is off by up to 345 µHa, worst at rs 10. Don't use Table VII for the unpolarized gas. We checked arXiv v1 only.
