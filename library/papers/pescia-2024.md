---
title: Message-passing neural quantum states for the homogeneous electron gas
authors: G. Pescia, J. Nys, J. Kim, A. Lovato and G. Carleo
year: 2024
link: https://doi.org/10.1103/PhysRevB.110.035108
code: none found
code_licence:
models: HEG3D
systems: simple cubic; N 14 and 54 unpolarized (rs 1 to 100), N 19 and 27 polarized, N 128 at rs 110 and 200
energy_kind: variational, projected
comparable: yes in convention (hartree per electron, Ewald); 14 electrons at rs 20, 50 and 100 bracket our entries
read: part
experiments:
entries:
added: 2026-12-23, Claude
---

**Main result:** Message passing builds backflow coordinates for a single determinant with few parameters. It matches or beats larger networks up to rs 100 and reaches 128 electrons. Read from arXiv 2305.07240.

**What we use it for:** The best yardstick for our 14-electron entries at rs 30 to 90, although it has no value at those densities.

**Watch out for:**

- **Our estimate, not a published number:** we drew a smooth curve through the 14-electron energies at rs 10, 20, 50 and 100, with powers -1, -3/2, -2 and -5/2 of rs. Our entries lie above it by about 23 (rs 30), 39 (40), 10 (60), 25 (70), 23 (80) and 7 µHa per electron (90). The [patunz-2026](patunz-2026.md) states lie 126 to 281 above. Including rs 5 moves the curve by 2 µHa or less. So our entries keep most of the neural gain and probably leave 10 to 40 µHa.
- At 54 electrons and rs 100 the state with crystal orbitals is 13 µHa lower than the plane-wave one. Both should be tried at low density.
- At 128 electrons one printed error bar has a doubled bracket.
- Fixed-node values in the tables use plane-wave nodes unless marked.
