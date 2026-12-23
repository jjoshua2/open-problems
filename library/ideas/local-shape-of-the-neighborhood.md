---
title: Quadrupole and sixfold terms around each electron
state: mixed
models: HEG2D, HEG3D
formulas: neighbor-star-contractions, periodic-distance-and-gaussian-field
code: moved-node-evaluators, star-contractions
carries_to: HEG3D, Hubbard
carry_tried: partly
experiments: E-118, V-018, F-027, V-084, V-085, E-026, F-020, F-140
added: 2026-12-23, Claude
---

**The idea:** contract traceless rank-two tensors of the neighbors at each center, with charge and spin signs, beside the vectors. Later, put every local and Fourier feature into one capped field and solve for all of them at once.

**Where it stands:** a full charge and spin quadrupole block gave one to five microhartree per electron in seven of eight tests, and the eighth, 114 electrons, was unresolved (E-118). The one-solve projection gave the best 3D 14-electron states until their nodes were moved (V-084), and its amplitude is still used there. A fixed direction does not carry over to other cells (F-027), and part of the apparent gain is really a radial term (F-020).

**Other problems** (partly tested, the rest is our inference): Used in both dimensions of the gas. On a lattice the quadrupole is the difference between horizontal and vertical neighbours, which is what sets a stripe direction.

**Not tried yet:** the joint block on the small cells that lack it (C-02).

Related: [local-bond-angle-correlations](local-bond-angle-correlations.md) for the version with saturating terms.
