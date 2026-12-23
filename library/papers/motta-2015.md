---
title: Imaginary time density-density correlations for two-dimensional electron gases at high density
authors: M. Motta, D. E. Galli, S. Moroni and E. Vitali
year: 2015
link: https://doi.org/10.1063/1.4934666
code: none given
code_licence:
models: HEG2D
systems: unpolarized, square cell, N 18 26 42 at rs 0.1 0.5 1, and N 18 at rs 2 (Table I)
energy_kind: projected, variational
comparable: same cells as PR 86 and hartree per electron, two columns are projected and the RPA column looks variational
read: part
experiments:
entries: 86
added: 2026-12-23, Claude
---

**Main result:** A phaseless auxiliary-field study of density response. Table I also gives ground-state energies from that method, from fixed-node diffusion with backflow, and from a Gaskell (RPA) trial state. Read from arXiv 1509.01219.

**What we use it for:** The only published energies for the high-density cells of PR 86 (18, 26 and 42 electrons).

**Watch out for:**

- **The column headed "RPA" looks like a published variational energy for all eight cells of PR 86, and it is lower than our entry in each.** The caption says it is calculated on the Gaskell trial wavefunction, which is a Slater-Jastrow state. At rs 1 it equals the Slater-Jastrow variational values of [kwon-1993](kwon-1993.md) within error (-0.1847 against -0.1847 at N = 26, -0.2215 against -0.22145 at N = 42). In hartree per electron it reads 40.14, 0.5065, -0.2489 and -0.2661 for N = 18 at rs 0.1, 0.5, 1 and 2, then 45.84 and 0.7520 for N = 26 and 42.18 and 0.6031 for N = 42 at rs 0.1 and 0.5. The leaderboard stores only the other two columns, so it lists no variational value there. The paper gives no error bars or bound statement for this column.
- **PR 86 is far above these values, as its text admits.** It is a bare plane-wave determinant. In µHa per electron the gap to the backflow diffusion value is about 96,000 at N = 18, rs 1 and 136,000 at N = 26, rs 0.5. Any Slater-Jastrow state would beat it.
- The auxiliary-field numbers are not upper bounds and sit above the diffusion ones at rs 1 and 2 by 1.8 to 4.0 mHa.
- Our Hartree-Fock value for N = 18 at rs 1 is -0.162438, so correlation is worth 95.6 mHa per electron there.
