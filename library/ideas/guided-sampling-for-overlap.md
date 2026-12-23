---
title: Sample a compromise density and reweight to several states
state: works
models: HEG2D
formulas: flow-length-continuation
code: overlap-guide
carries_to: Hubbard, tJ, J1J2, HEG3D
carry_tried: no
experiments: E-167, E-168
added: 2026-12-23, Claude
---

**The idea:** Choose the sampled density by a small convex fit so that both the short-flow and the long-flow state keep enough weight.

**Where it stands:** The forecast weight fractions held on fresh samples and comparisons that failed before could be made. A guide tuned for one state only broke the reference state.

**Other problems** (our inference, not tested): Nothing in it depends on the model. Useful for comparing two lattice states, such as stripes with charge period 8 and 12, whose own samples hardly overlap.

**Not tried yet:** Independent kinds of proposals for the small effects that depended on the starting condition.
