---
title: Choose the shape and strength of the outer amplitude
state: mixed
models: HEG2D
formulas: spectral-motion-amplitude, reciprocal-outer-rule, imaginary-time-displacement-amplitude
code: constrained-amplitude-solver, response-polynomials, spectral-capped-adapter
carries_to: HEG3D
carry_tried: no
experiments: V-052, V-054, V-055, V-056, E-046, E-047, E-051, E-052, E-053, E-072, E-164, F-054, F-055, F-059, F-060, F-061, F-063
added: 2026-12-23, Claude
---

**The idea:** keep one displacement field and change only how strongly the potential and the motion cost enter, either by a rule in density, by a function of the strain, or by one small solve on a pilot sample.

**Where it stands:** the reciprocal rule is the simple choice for plain starting states and held up on cells it had not seen. The spectral shape is better on the neural state at low density. Unbounded powers of the strain look good on ordinary draws and fail the compression screen. The best strength depends on what the starting state already contains, so no density rule alone will settle it. Doubling the number of steps only pays if the amplitude is doubled too.

**Other problems** (our inference, not tested): The reciprocal rule has one number per density and could be fitted once in 3D. No lattice version, because it scales a continuous motion.

**Not tried yet:** the pilot solve at the target as a routine step, checked on fresh draws. The two-product shortcut in a real run.
