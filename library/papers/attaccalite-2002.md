---
title: Correlation energy and spin polarization in the 2D electron gas
authors: C. Attaccalite, S. Moroni, P. Gori-Giorgi and G. B. Bachelet
year: 2002
link: https://doi.org/10.1103/PhysRevLett.88.256601
code: none given
code_licence:
models: HEG2D
systems: square cell, plane-wave and backflow nodes; N 58 unpolarized and N 57 polarized at rs 1 to 30 (Table I); fits over about 20 sizes
energy_kind: projected, extrapolated
comparable: no: same cells as ours but a model Coulomb potential instead of the Ewald sum
read: part
experiments:
entries:
added: 2026-12-23, Claude
---

**Main result:** Fixed-node diffusion energies over density and polarization, and the standard analytic fit of the 2D correlation energy (Eqs. 3 and 4, Table II). Backflow lowers the unpolarized fluid more than the polarized one. Read from arXiv cond-mat/0109492.

**What we use it for:** Reference parametrization for the 2D correlation energy at infinite size.

**Watch out for:**

- **Table I looks like our cells and is not.** N = 58 and N = 57 in a square box, hartree per electron, but the long-range part of the interaction is a model potential chosen to shrink size effects. Its total energies must not be set beside Ewald energies. The leaderboard has no row from this paper.
- The fit also differs from later data. Values with better backflow are lower, see [drummond-2009-fermi-fluid](drummond-2009-fermi-fluid.md).
- Table I uses 200 walkers and one finite time step per density.
