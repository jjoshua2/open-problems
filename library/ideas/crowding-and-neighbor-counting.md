---
title: Correlate how many close neighbors an electron has, not only their directions
state: mixed
models: HEG2D, HEG3D
formulas: crowding-term, neighbor-star-contractions
code: mixed-outer-layer, star-contractions
carries_to: Hubbard, tJ
carry_tried: no
experiments: V-002, E-009, E-105, V-088, F-005, F-006, F-110, V-017, V-016, V-095, V-082, E-107, E-022, E-106, E-021, F-025, F-123, F-124, F-126
added: 2026-12-23, Claude
---

**The idea:** a vector sum vanishes for balanced neighbors, so it cannot see a crowded but symmetric shell. Products of scalar weights with distinct neighbors can. First as four- and five-electron contractions of a shell window, later as one crowding scalar.

**Where it stands:** the crowding scalar still gives a gain on the best large states, about half a microhartree per electron or less. The window version was a big step on a weaker 74-electron parent and has since been overtaken by the smooth fields there. Coefficients that looked universal ($-1/32$, $1/6$) are not (F-110, E-022, F-126).

**Other problems** (our inference, not tested): Count holes or doublons around a site and correlate the counts, beside the usual pair Jastrow. That is a cheap many-body term which pair Jastrows miss, and it sees where a stripe is wide or narrow.

**Not tried yet:** crowding with spin-dependent weights. Crowding on the small 26 to 42 electron entries.
