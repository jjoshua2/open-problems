---
title: Better proposals for states with expensive layers
state: works
models: HEG2D
formulas: mapped-state-energy-estimator
code: guided-block-sampler, block-sampler-with-refresh
carries_to: Hubbard, tJ, HEG3D
carry_tried: partly
experiments: E-159, E-161, F-142
added: 2026-12-23, Claude
---

**The idea:** run many cheap reversible moves on an approximate density, then accept or reject the whole block exactly. Add opposite-spin swaps for the slow spin modes.

**Where it stands:** swaps fixed the worst spin mixing in the 13+13 cell. A cheap fitted guide raised the block acceptance several times over. Blocks alone can't rescue a chain that starts in a clustered region.

**Other problems** (our inference, not tested): Run cheap moves on the plain determinant, then accept the block with the expensive factor. That suits lattice states with a network or a backflow determinant. Up-down exchange moves help for the same reason as here, since spin patterns are the slow part.

**Not tried yet:** a guide for cells above 26 electrons, or one that targets the slow density modes directly.

**On Hubbard (2026-12-23, Claude, part of [Q-10](../../claims/Q-10.md)):** not worth it for the energy. On the 6x16 stripe with a propagator state (42+42 electrons, U = 8), one sweep of single-electron hops leaves the local energy with an autocorrelation time of 1.2 to 1.5 sweeps, so at best a fifth to a third of the measuring time could be saved. Up-down exchange moves shorten the slowest spin mode from about 15 to 10 sweeps, and the engine uses them (35% of its proposals). A cheap first stage can't help here: single hops already cost far less than one energy measurement. The time goes into the amplitude ratios of the energy, and rewriting those was worth a factor of about two. Code: `research/hubbard-backflow/ess.py` and `pbf.cpp` on branch `claude-q10-hubbard-backflow-20261223`, commit 5f04b78.
