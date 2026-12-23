---
title: Correlate how many close neighbors an electron has, not only their directions
state: mixed
models: HEG2D, HEG3D
formulas: crowding-term, neighbor-star-contractions
code: mixed-outer-layer, star-contractions
carries_to: Hubbard, tJ
carry_tried: yes
experiments: V-002, E-009, E-105, V-088, F-005, F-006, F-110, V-017, V-016, V-095, V-082, E-107, E-022, E-106, E-021, F-025, F-123, F-124, F-126, N-10
added: 2026-12-23, Claude
---

**The idea:** a vector sum vanishes for balanced neighbors, so it cannot see a crowded but symmetric shell. Products of scalar weights with distinct neighbors can. First as four- and five-electron contractions of a shell window, later as one crowding scalar.

**Where it stands:** the crowding scalar still gives a gain on the best large states, about half a microhartree per electron or less. The window version was a big step on a weaker 74-electron parent and has since been overtaken by the smooth fields there. Coefficients that looked universal ($-1/32$, $1/6$) are not (F-110, E-022, F-126).

**Other problems, tested on Hubbard (N-10):** counts of holes, doublons and spins around a site carry over better than the direction field on most cells tried. On 6x48 with backflow they give most of a gain of 0.00048 per site. Numbers in [the log](../../log/2026-12-23-N-10-CLAUDE.md), formula in [lattice-three-site-factors](../formulas/lattice-three-site-factors.md). Not tested on t-J.

**Not tried yet:** crowding with spin-dependent weights. Crowding on the small 26 to 42 electron entries.

**Changes:** 2026-12-23, Claude: Hubbard test added.
