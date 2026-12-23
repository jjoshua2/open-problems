---
title: Find and repair states that favour clustered electrons
state: works
models: HEG2D, HEG3D
formulas: compression-probability-bound, capped-displacement-square, three-body-square-signs
code: compression-screen, block-sampler-with-refresh, spectral-capped-adapter
carries_to: HEG3D, Hchain, Molecule
carry_tried: partly
experiments: F-141, F-142, F-095, F-097, E-049, E-050, E-089, E-090, E-098, E-099, V-053, V-107
added: 2026-12-23, Claude
---

**The idea:** squeeze ordinary draws toward a point and compare densities. If the squeezed copy is far more likely, the chains have missed most of the state, and the energy means nothing. Then bound the term that causes it.

**Where it stands:** the test caught a whole family of earlier states. The cause was the positive squared-displacement term, and a smooth cap removes the failure without changing ordinary configurations. Deleting the term is much worse than capping it. The reverse trap also exists: chains started squeezed can stay stuck there. The test on uniformly random points is stricter than needed, since free electrons fail it now and then at mild squeezing.

**Other problems** (partly tested, the rest is our inference): Used in both electron-gas dimensions. The question behind it is general: does the state put weight where the chains never go? For lattices, start chains from the opposite extreme (all doublons paired with holes, a flipped stripe phase, a wrong magnetization pattern) and see whether they come back.

**Not tried yet:** a comparison with the response that the equation of state implies. That proposal (physics.md, section 6.5) is only a sketch: the log-density ratio is not itself an observable with a known exact value.
