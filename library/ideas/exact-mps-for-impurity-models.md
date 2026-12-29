---
title: Matrix product states for impurity models, scored exactly
state: works
models: Impurity
formulas: anderson-impurity-kanamori, mps-energy-and-truncation-error
code: dmrg-impurity-tenpy, verifier-mps-route
carries_to: Hchain, tJ, Hubbard
carry_tried: no
experiments: E-141, E-142, E-143, E-144, E-175, E-176, F-135
added: 2026-12-23, Claude
---

**The idea:** order the impurity orbitals first and the baths after them on a chain, run DMRG, and let the verifier contract the energy exactly. The energy has no sampling error. An independent local-energy check still requires sampling.

**Where it stands:** entries cover plain 9 and 19 and spin-orbit 9. Spin-orbit 19 now has a [research trial](../../research/impurity-soc-oracle/README.md) above the reference. The gains over the published energies are a few parts in a trillion, so they are ties in physics and only count by the rules. The official verifier still refuses these files: everything waits for our patch.

A larger bath needs about the same bond dimension for the physics but more for the last digits, because the entangled stretch widens.

**Other problems** (our inference, not tested): Hydrogen chains are the natural next case: one-dimensional, short-ranged entanglement, and our entries there are plain Hartree-Fock (see O-43). Narrow Hubbard and t-J cylinders work too, but fully periodic cells need far larger bonds.

**Not tried yet:** 119 and 309 bath sites, natural orbitals of the bath, a fork-shaped network (O-42).

**Changes**

- 2026-12-29, Codex. Distinguished the three submitted states and the new pilot. Added the sampling requirement.
