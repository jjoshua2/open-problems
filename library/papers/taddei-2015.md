---
title: Iterative backflow renormalization procedure for many-body ground-state wave functions of strongly interacting normal Fermi liquids
authors: M. Taddei, M. Ruggeri, S. Moroni and M. Holzmann
year: 2015
link: https://doi.org/10.1103/PhysRevB.91.115106
code: none given
code_licence:
models: helium-3
systems: 2D helium-3 at freezing density, N 26 and 58 unpolarized, N 29 polarized
energy_kind: variational, projected, exact
comparable: no: helium
read: part
experiments:
entries:
added: 2026-12-23, Claude
---

**Main result:** Repeats the backflow step several times, each layer using the coordinates of the one before, with new pair and three-body terms on each layer (Eqs. 2 to 4). For 26 atoms the variational energy falls from 2.688 K with one step to 2.400 K with five. A linear extrapolation in variance lands near the exact transient estimate. Read from arXiv 1501.02199.

**What we use it for:** Direct precedent for our multi-step displacement states. Also the source of the variance extrapolation as an independent estimate.

**Watch out for:**

- Each layer adds 17 parameters and new functions. Our iterated maps reuse one frozen field, which is a much smaller family.
- Gains shrink fast: the first extra step gives most of it. For the polarized system the total gain is far smaller.
- The gains are for helium.
