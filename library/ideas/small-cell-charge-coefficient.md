---
title: Learn one charge coefficient on 13 electrons and reuse it
state: mixed
models: HEG2D
formulas: one-coefficient-gaussian-charge
code: periodic-cell26-geometry, tangent-residual-screen
experiments: V-064, E-078, F-082, F-083, F-084, F-085, F-086
added: 2026-12-23, Claude
---

**The idea:** Fit the strength of one Gaussian in the charge channel on the smallest triangle and use it, with a density power, on other polarized cells.

**Where it stands:** It lowered every polarized transferred state it was tried on, 13 to 31 electrons. It raised the energy of the balanced neural states at all densities, because there the same shells were already optimized: the term is just a shift of existing coefficients. Removing or refitting the neural part did not change that. A 7-electron cell failed the compression check.

**Not tried yet:** Nothing recommended. If the shells of a state can be optimized, optimize them.
