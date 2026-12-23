---
title: Smooth local dipole and quadrupole terms in the amplitude
state: mixed
models: HEG2D
formulas: periodic-angular-moments
code: periodic-cell26-geometry
carries_to: J1J2, tJ
carry_tried: no
experiments: V-062, F-078, F-080, F-081, F-092
added: 2026-12-23, Claude
---

**The idea:** Reward local imbalance and penalize local shear with saturated sums of pair vectors, a cheap three-electron correlation without a cusp.

**Where it stands:** A clear gain on the portable analytic 26-electron state at two densities. A loss on the capped neural state, whose displacement term already covers it. Orders trained on the triangle do not carry over to the square, partly because the square has a fourth-order background even without correlation.

**Other problems** (our inference, not tested): The lattice version is a plaquette or bond-direction term that rewards or punishes local bond order, saturated so that it can't run away.

**Not tried yet:** Angular terms trained with the uniform background removed from the start, on the state that will use them.
