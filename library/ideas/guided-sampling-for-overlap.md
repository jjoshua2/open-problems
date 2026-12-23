---
title: Sample a compromise density and reweight to several states
state: works
models: HEG2D
formulas: flow-length-continuation
code: overlap-guide
experiments: E-167, E-168
added: 2026-12-23, Claude
---

**The idea:** Choose the sampled density by a small convex fit so that both the short-flow and the long-flow state keep enough weight.

**Where it stands:** The forecast weight fractions held on fresh samples and comparisons that failed before could be made. A guide tuned for one state only broke the reference state.

**Not tried yet:** Independent kinds of proposals for the small effects that depended on the starting condition.
