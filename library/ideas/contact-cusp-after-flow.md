---
title: Repair the electron contact slope behind backflow and a map
state: mixed
models: HEG2D
formulas: contact-slope-after-flow
code: gaussian-profile-state
experiments: E-065, E-066, F-068
added: 2026-12-23, Claude
---

**The idea:** Move the short pair term to physical coordinates and remove the linear part of the same-spin backflow at contact.

**Where it stands:** The slope formula is right and the patch works. Moving the pair term lowers the energy a little on nearly every cell. The backflow patch itself is worth nothing in energy because like spins almost never touch.

**Not tried yet:** The patch as a cure for rare local-energy spikes in a long run was not measured.
