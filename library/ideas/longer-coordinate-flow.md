---
title: More map steps with an amplitude that stays a square
state: mixed
models: HEG2D
formulas: flow-length-continuation
code: long-flow-state-arc, overlap-guide
carries_to: Hubbard
carry_tried: no
experiments: E-072, E-073, E-074, E-075, E-076, E-077, V-063
added: 2026-12-23, Claude
---

**The idea:** Go from 8 to 16 and more map steps on the 26-electron neural state and continue the amplitude from fits at two lengths.

**Where it stands:** Sixteen steps beat eight, and six pair Gaussians add a little more. Beyond 16 the new amplitude repairs the damage of the old law but the net gain is not resolved. The cost of longer flows can be predicted from two small matrices, also on the triangle, though there the joint saving is underestimated.

**Other problems** (our inference, not tested): Repeated steps correspond to several propagator layers. Our result says that the price of each layer must be refitted with depth, and that gains fade after a few.

**Not tried yet:** Training the network through the map in place of adding the map afterwards (O-17, O-19).
