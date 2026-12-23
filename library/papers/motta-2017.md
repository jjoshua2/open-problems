---
title: Towards the solution of the many-electron problem in real materials: equation of state of the hydrogen chain with state-of-the-art many-body methods
authors: M. Motta, D. M. Ceperley, G. K.-L. Chan, J. A. Gomez, E. Gull, S. Guo and 15 others (Simons Collaboration)
year: 2017
link: https://doi.org/10.1103/PhysRevX.7.031059 (read as https://arxiv.org/abs/1705.01608)
code: data only: https://github.com/simonsfoundation/hydrogen-benchmark-PRX
code_licence: data CC BY 4.0 according to the leaderboard
models: Hchain
systems: open and periodic chains of 10 to 102 atoms, bond lengths 1.0 to 3.6 bohr, STO-6G to complete basis
energy_kind: variational, projected, extrapolated, exact
comparable: yes: total energies in hartree with nuclear repulsion, same bond lengths and basis
read: part
experiments: E-145, O-43
entries: 89, 90
added: 2026-12-23, Claude
---

**Main result:** many independent methods are run on the same hydrogen chains, and the best of them agree to better than a millihartree per atom. The raw data are public, one file per size, bond length, method and basis.

**What we use it for:** our four 22-atom rows. The only published value on each is phaseless auxiliary-field Monte Carlo, which is projected and so not a bar. Energies per atom, in hartree:

| Bond length (bohr) | Published, projected | Our Hartree-Fock entry | What Hartree-Fock misses |
|---:|---:|---:|---:|
| 1.0 | -0.35754 | -0.34981 | 0.0077 |
| 1.4 | -0.51444 | -0.50363 | 0.0108 |
| 1.8 | -0.54115 | -0.52558 | 0.0156 |
| 2.8 | -0.50541 | -0.46665 | 0.0388 |

**Watch out for:**
- **The README text of pull requests 89 and 90, and note E-145, say that correlation is worth 0.1 to 0.3 hartree per atom on these rows. That is too large.** The table above gives 0.008 to 0.039, so even the low end of that range is 13 times too big at 1.0 bohr and 2.6 times at 2.8. Even at 3.6 bohr (20 atoms) it is 0.071.
- An unrestricted determinant would already beat our restricted one at the longer bonds. For 30 atoms in the same basis the data set has -0.49243 (unrestricted) against -0.46698 (restricted) per atom at 2.8 bohr, and -0.52786 against -0.52557 at 1.8 bohr. The verifier's `det:` format has separate `phi_up` and `phi_dn`, so no new code is needed.
- The 22-atom numbers are only in the data set, not printed in the paper.
- The paper says "bohr" for lengths. An isolated STO-6G atom is -0.471039, not -0.5.
- Restricted coupled cluster fails badly at long bonds (-0.664 per atom for 10 atoms at 3.6 bohr, far below the exact -0.48187). Those rows are not bounds.
