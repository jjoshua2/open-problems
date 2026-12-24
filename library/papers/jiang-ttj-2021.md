---
title: Ground state phase diagram of the t-t'-J model
authors: Shengtao Jiang, Douglas J. Scalapino, Steven R. White
year: 2021
link: https://doi.org/10.1073/pnas.2109978118 (read as https://arxiv.org/abs/2104.10149)
code: none given (uses the ITensor library)
code_licence:
models: tJ
systems: cylinders 6 and 8 around, up to 50 long; J=0.4; t' from -0.3 to 0.3
energy_kind: none
comparable: no: no table of energies, and longer cylinders than ours
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** At t'=0 the 8-wide cylinder has ordinary stripes: hole-rich lines two or three sites wide, with the antiferromagnet flipped across them. Paired states without stripes lie only slightly higher. A positive t' favours uniform pairing, a negative one suppresses pairing.

**Energies against the listed ones:** no cell matches.

**What we use it for:** how experts avoid wrong DMRG states on these lattices.

- Start from several different product states and compare the energies. Don't trust one run.
- Use a temporary staggered field on the edges to start the order, then remove it.
- Let one parameter vary slowly along a long cylinder. Competing states then sit side by side, and the lattice itself shows which one wins.
- A moderate bond dimension breaks spin symmetry, as a magnet does. 3,000 to 4,000 ordinary states were enough for local densities on width 8, not for energies.
- A one-site-wide stripe with undoped two-leg ladders in between is a known wrong state near 7% holes at t'=0, about 0.001 per site too high.

**On our CPUs:** Yes, as procedure only. It costs two or three extra short runs per cell.

**Watch out for:**

- With full spin symmetry, as in our code, no staggered field can be applied. The start must then be set through the hole positions or by a first run without spin symmetry (our remark).
- At t'=0 the paired and striped states are close, so the winner can change with the lattice shape.
