---
title: Jastrow correlation factor for periodic systems
authors: T. M. Whitehead, M. H. Michael and G. J. Conduit
year: 2016
link: https://doi.org/10.1103/PhysRevB.94.035157
code: none given
code_licence:
models: HEG3D
systems: N 114 (57+57) in a cube at rs 4, checked with 33 and 81 per spin
energy_kind: variational, projected
comparable: no: quality is given as a share of the correlation energy at a density we do not enter
read: part
experiments:
entries:
added: 2026-12-23, Claude
---

**Main result:** A pair term built from one periodic distance that is spherical near contact and follows the cell symmetry far away (Eq. 4, and Eqs. 5 and 6 for general cells). It reaches the accuracy of the usual radial plus plane-wave pair with fewer parameters and about 40% less time. Read through a web reader on arXiv 1607.05921.

**What we use it for:** Guidance for periodic pair coordinates that keep the contact slope and the cell symmetry.

**Watch out for:**

- Tested on the 3D gas at one density. The gain at low density or in 2D is not shown.
- It changes the pair term only, so it cannot improve nodes.
