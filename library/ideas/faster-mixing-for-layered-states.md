---
title: Better proposals for states with expensive layers
state: works
models: HEG2D
formulas: mapped-state-energy-estimator
code: guided-block-sampler, block-sampler-with-refresh
carries_to: Hubbard, tJ, HEG3D
carry_tried: no
experiments: E-159, E-161, F-142
added: 2026-12-23, Claude
---

**The idea:** run many cheap reversible moves on an approximate density, then accept or reject the whole block exactly. Add opposite-spin swaps for the slow spin modes.

**Where it stands:** swaps fixed the worst spin mixing in the 13+13 cell. A cheap fitted guide raised the block acceptance several times over. Blocks alone can't rescue a chain that starts in a clustered region.

**Other problems** (our inference, not tested): Run cheap moves on the plain determinant, then accept the block with the expensive factor. That suits lattice states with a network or a backflow determinant. Up-down exchange moves help for the same reason as here, since spin patterns are the slow part.

**Not tried yet:** a guide for cells above 26 electrons, or one that targets the slow density modes directly.
