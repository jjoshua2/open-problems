---
title: Nearest-neighbour backflow for a Hubbard determinant
origin: paper
source: wu-2024, marino-becca-tocchio-2022
models: Hubbard
status: unchecked
checked_how: read from the JAX code of PR #30 by Claude, 2026-12-23; not compared with the papers' equations
code: alkaplan-hubbard-6x48
experiments: Q-10
carries_to: tJ
carry_tried: no
added: 2026-12-23, Claude
---

$$
\tilde\phi_k(i) = e_i(x)\,\phi_k(i) + \sum_{j\in nn(i)} c_{ij}(x)\,\phi_k(j)
$$

**Symbols:** phi_k(i) is mean-field orbital k at site i, and x the configuration. For an up electron on a doubly occupied site i, c_ij is b1 when j is empty and b3 when j holds a single down electron, and e_i is b4 when any neighbour is empty. For an up electron alone on site i, c_ij is b2 when j holds a single down electron and b3 when j is empty, and e_i is 1. Spin down is written in holes: the same rule holds with doubly occupied and empty swapped, and the c_ij change sign. The amplitude is the determinant of these rows times a charge and spin Jastrow factor.

**Holds when:** it is an ansatz, so any parameters give an upper bound. In the published 6x48 state b1, b2 and b3 differ between the long and the short direction. PR #30 frees them per site and neighbour.

**In the code:** [`make_logpsi` in sjb.py](https://github.com/alkaplan/qmbl-hubbard-6x48/blob/1b9736ab4dc4c32c4b8c1bd28bdb5922a3dcd427/u8-nf132/stripes/sjb.py).

**Other problems** (our inference, not tested): with double occupancy removed only the hole-spin channels remain.
