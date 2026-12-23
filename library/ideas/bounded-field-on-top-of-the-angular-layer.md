---
title: Put the capped periodic field on top of the angular terms
state: mixed
models: HEG2D, HEG3D
formulas: bounded-periodic-field-2d, unified-spin-charge-field-3d, periodic-distance-and-gaussian-field
code: bounded-field-states-2d, moved-node-packaged-states-3d
carries_to: Hubbard, J1J2
carry_tried: no
experiments: E-094, V-101, V-084, V-100, E-111, V-019
added: 2026-12-23, Claude
---

**The idea:** two agents had built two amplitude layers, angular terms with a hard cutoff and smooth fields on the torus with a cap. Fit one coefficient on the first and all of the second together, and cap the sum.

**Where it stands:** better than the angular layer alone at 26 electrons, $r_s=10$ and less clearly at 37, $r_s=20$ (E-094). The field alone loses against the angular layer on polarized 21-electron cells (V-101). In 3D at 14 electrons one field fitted in a single solve replaced the whole stack and was better at every density (V-084). That is the direction to copy: refit one field, don't pile up layers.

**Not tried yet**
- A single joint solve in 2D over the periodic field, the 45 split angular terms and the 30-term block, replacing the stack in [#43](https://github.com/quantum-many-body-leaderboard/open-problems/pull/43), [#45](https://github.com/quantum-many-body-leaderboard/open-problems/pull/45), [#47](https://github.com/quantum-many-body-leaderboard/open-problems/pull/47).
- Spin shells (E-111) in the 2D version. The first eight 2D shells may end too low in wavevector, see F-030.

**Other problems** (our inference, not tested): The general part is the method: put every linear amplitude term under one smooth cap and solve for all of them at once. Lattice features would be local density, doublon-hole and spin products.
