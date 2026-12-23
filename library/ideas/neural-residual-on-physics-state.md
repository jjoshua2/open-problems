---
title: Small neural correction on top of a physical state
state: overtaken
models: HEG2D
formulas: 
code: bounded-sr-update, paired-influence-statistics
carries_to: Hubbard, tJ, J1J2
carry_tried: no
experiments: V-023, V-024, V-025, V-026, V-027, E-031, E-091, E-160
added: 2026-12-23, Claude
---

**The idea:** freeze the Slater-Jastrow-backflow fit and train a small network, zero at the start, first in the Jastrow and then in the backflow.

**Where it stands:** each part gave a small gain that shows in paired runs and not in separate absolute energies. Training both parts in one solve, regularizing the projection more strongly and putting the block limits inside the solve all helped. The physical layers added later gained more with far fewer numbers. The checkpoints of this line carry the uncapped square, so use them only with [the cap](../formulas/capped-displacement-square.md).

**Other problems** (our inference, not tested): Start the network at zero on top of the stripe or pairing state. The lesson to carry over is order: physical terms first, since they later replaced most of what the network had learned.

**Not tried yet:** retraining the network after the cap and the physical layers are in place, instead of keeping its old weights.
