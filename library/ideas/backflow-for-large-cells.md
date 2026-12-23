---
title: A few smooth backflow terms on the 54, 74 and 114 electron states
state: mixed
models: HEG2D, HEG3D
formulas: r-backflow-term, distinct-neighbor-field
code: mixed-outer-layer
carries_to: Hubbard, tJ
carry_tried: partly
experiments: V-075, V-073, E-104, E-005, F-003, F-007, F-014, F-114, V-080
added: 2026-12-23, Claude
---

**The idea:** put the same radial fields that work in the amplitude into the displacement of the orbitals, with a matched change of the amplitude.

**Where it stands:** in 3D at 54 electrons it helped twice, first a compact term and then a three-field mix. One radial shape carries nearly all of it (E-104). In 2D most attempts are zero within errors. A single $R$ term gave a small resolved gain at 114 electrons and none at 74.

**Other problems** (partly tested, the rest is our inference): Nearest-neighbour backflow is the published route on Hubbard stripes and Q-10 is trying it on our 8x48 state. On a lattice the displacement becomes a mix of orbital rows from neighbouring sites, weighted by doublon and hole patterns ([formula](../formulas/nearest-neighbour-backflow-hubbard.md)). The lesson to keep is that one well-chosen channel carried nearly all of the gain.

**Not tried yet:** spin-dependent versions of the $R$ term in 2D. A longer independent run at 114 electrons (O-01).
