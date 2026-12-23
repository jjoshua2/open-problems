---
title: Avoid the cubic cost of the map Jacobian
state: open
models: HEG2D
formulas: flow-volume-local-blocks, gaussian-wavelength-profile
code: flow-volume-estimator, particle-mesh-flow
carries_to: HEG3D
carry_tried: no
experiments: E-166
added: 2026-12-23, Claude
---

**The idea:** Split the determinant of each step into local blocks, the two translations and a near-identity rest, and estimate the rest with one random vector that is shared between the states being compared.

**Where it stands:** Exact identity, always-positive weights and very small extra noise on saved samples of up to 50 electrons. It has never driven a simulation and no crossover with the dense code is known.

**Other problems** (our inference, not tested): Needed for any state that moves electrons by a map. In 3D the determinants are larger, so it would pay earlier.

**Not tried yet:** A timed run at 100 electrons or more, and the growth of the noise with N.
