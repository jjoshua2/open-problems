---
title: Predict the energy of a longer map or stronger amplitude before sampling
state: mixed
models: HEG2D
formulas: motion-amplitude-interaction-law, amplitude-response-derivatives
code: response-polynomials
carries_to: Hubbard, tJ, J1J2
carry_tried: no
experiments: V-106, E-060, E-061, E-062, E-084, E-162, E-163, E-165, F-062, F-063, F-100, F-143
added: 2026-12-23, Claude
---

**The idea:** split the effect of doubling the motion, doubling the amplitude and doing both. Predict each part from density, from draws at a nearby density, or from the first three steps of the map.

**Where it stands:** the mixed part follows a simple density law across sizes and spins for plain states. The two separate costs do not, because motion and amplitude nearly cancel and small changes in the starting state shift both. Draws at a neighbouring density predict them reasonably. Three steps of the map predict eight almost exactly except at very high density, where a second form of the kinetic energy is also less noisy.

**Other problems** (our inference, not tested): For any linear change of the log amplitude, the gradient and two small matrices from saved samples forecast the gain before a new run. Forecasts for terms that move nodes were unreliable here and will be there.

**Not tried yet:** changing one feature of the starting state at a time to see which one moves the separate costs. More work on this is recorded under HEG2D-size.
