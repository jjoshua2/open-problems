---
title: Ground state of the two-dimensional electron gas
authors: B. Tanatar and D. M. Ceperley
year: 1989
link: https://doi.org/10.1103/PhysRevB.39.5005
code: none given
code_licence:
models: HEG2D
systems: square cell, Gamma; polarized N 21 37 57 69 113 at rs 5 to 75; unpolarized N 26 42 58 74 114 at rs 1 to 50
energy_kind: variational, projected
comparable: yes for the variational rows (same cell, Ewald with own images, no size correction); the GFMC rows are projected and look too low
read: not opened
experiments: F-095, V-023, V-071, E-090, E-097
entries: 15, 16, 17, 18, 19, 20, 21, 22, 54, 55, 56, 57, 63, 66, 74, 77, 78, 79, 92, 94, 95, 96, 97, 98, 110, 111, 113, 114, 115, 116, 132, 133, 136, 137, 139, 141, 146, 147, 151, 158
added: 2026-12-23, Claude
---

**Main result:** Slater-Jastrow energies of the 2D gas in finite square cells, with a parameter-free RPA (Gaskell) pair term and plane-wave determinants. Table I holds the normal fluid and Table II the fully polarized one. The leaderboard has 72 rows: 60 variational (30 per polarization) and 12 fixed-node Green's function rows (N = 58 and N = 57 only).

Source of this entry: the leaderboard's own data rows, whose notes say every number was checked against the page image. We did not open the paper.

**What we use it for:** It is still the official "best variational value" for most polarized cells and for the larger unpolarized ones, so many of our margins are measured against it.

**Watch out for:**

- **Units.** Printed in rydberg per electron. Half of that is hartree. We recomputed all 72 rows from the printed strings and all agree.
- **It is a weak bar.** This is a two-body Jastrow with no backflow, no three-body term and no energy optimisation. Beating it by many standard errors says little about quality. Where the same cell has a better published state, use that: at 58 electrons and rs 5 see [drummond-2009-fermi-fluid](drummond-2009-fermi-fluid.md).
- **The N = 58 fixed-node rows are too low to trust.** With the same plane-wave nodes, later runs are higher: at rs 5 this table gives -149900 µHa per electron, [Kwon 1993](kwon-1993.md) gives -149000 and [Drummond and Needs](drummond-2009-fermi-fluid.md) give -149177 ± 8. At rs 10 it is 340 lower than Kwon and at rs 20 it is 125 lower. Energies with better (backflow) nodes are also higher than these rows, which a correct fixed-node energy cannot be. The cause (time step, population or something else) is our guess, not a published statement.
- **One odd error bar.** N = 37 at rs 30 is printed as 0.063774(1), an error 6 to 20 times smaller than its neighbours in density and size. Don't lean on that sigma.
- Energies have no finite-size correction. The paper's extrapolated values are a different quantity.
