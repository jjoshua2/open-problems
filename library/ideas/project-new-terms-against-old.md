---
title: Add only what the trial cannot already do
state: mixed
models: HEG2D
formulas: one-coefficient-gaussian-charge
code: tangent-residual-screen
carries_to: Hubbard, tJ, J1J2, HEG3D
carry_tried: partly
experiments: E-079, E-080, E-081, F-087, F-088, F-089
added: 2026-12-23, Claude
---

**The idea:** Before adding a feature, remove the part that old coefficients can represent, measured in the kinetic metric, and compare against retraining the old coefficients alone.

**Where it stands:** The control was the useful part: refitting ten old coefficients gained a small, repeated amount at two densities. The two new correlations looked significant in the first two runs and vanished in the longer one. The bounded update does nothing on the triangle because its argument sits deep in the cap.

**Other problems** (partly tested, the rest is our inference): Model-independent and already used in 3D. Refit the old coefficients as a control before crediting any new lattice feature.

**Not tried yet:** A direct comparison of the 91-coefficient refit with the ten-coefficient one (O-18).
