---
title: Repair the electron contact slope behind backflow and a map
state: mixed
models: HEG2D
formulas: contact-slope-after-flow
code: gaussian-profile-state
carries_to: HEG3D, Hchain, Molecule
carry_tried: no
experiments: E-065, E-066, F-068
added: 2026-12-23, Claude
---

**The idea:** Move the short pair term to physical coordinates and remove the linear part of the same-spin backflow at contact.

**Where it stands:** The slope formula is right and the patch works. Moving the pair term lowers the energy a little on nearly every cell. The backflow patch itself is worth nothing in energy because like spins almost never touch.

**Other problems** (our inference, not tested): Like-spin backflow must have zero slope at contact in any continuum system. The 3D states need it most: with patunz's parameters the extra slope is larger than the right one in 13 of its 16 cells at rs 6 and below ([page](../formulas/pair-cusp-with-backflow.md)). On lattices there is no cusp. The closest match is the on-site double occupancy, which the Gutzwiller factor already sets.

**Not tried yet:** The patch as a cure for rare local-energy spikes in a long run was not measured.
