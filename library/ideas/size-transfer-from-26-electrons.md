---
title: One small fitted gas supplies trial states for other sizes
state: mixed
models: HEG2D
formulas: charge-transfer-across-size, spin-conversion-half-contrast
code: size-transfer-generator
carries_to: HEG3D, Hubbard
carry_tried: no
experiments: V-057, V-058, E-058, E-059, E-062, F-065, F-066, F-067
added: 2026-12-23, Claude
---

**The idea:** Fit once at 26 electrons. Keep the short range in bohr, rebuild the determinant, and carry the charge part as a ratio to the finite-cell RPA in q = k r_s.

**Where it stands:** At 18 to 58 electrons near r_s 30 the result starts about as low as a plain state fitted at that size. It gets worse for polarized targets at r_s 40. Every simpler rule for the Fourier shells (copy, volume, none, RPA alone) was worse or failed. A polarized source beats a converted balanced one. The original code counts the radial compensation twice.

**Other problems** (our inference, not tested): Carry the charge part as a ratio to a weak-coupling formula evaluated on the target cell, not as raw numbers. On Hubbard take the momenta of the target cell and keep the ratio by physical wavevector.

**Not tried yet:** A growing band of wave numbers above eight shells has no parameters at large N (O-25). Open shells need another nodal rule (O-26). Nothing here has been compared after a full re-optimization at the target.
