---
title: Move the whole wavefunction along gradients of density waves
state: overtaken
models: HEG2D
formulas: structure-factor-amplitude-rule, mapped-state-energy-estimator, particle-label-splits
code: mapped-state-adapter
carries_to: Hubbard
carry_tried: no
experiments: V-034, V-035, V-036, V-037, V-038, V-040, V-041, E-034, E-035, E-036, E-037, E-038, F-037, F-038, F-039
added: 2026-12-23, Claude
---

**The idea:** use the gradient of a symmetric density-wave power or triple product as a displacement field, repeated in small invertible steps, with an amplitude on the same modes.

**Where it stands:** it worked step by step on the 26-electron cell and each layer was then replaced by a better one, ending in the [Gaussian field](gaussian-path-backflow.md). The lesson that lasted is that motion and amplitude must be fitted together: the same amplitude hurts when the motion is removed. The structure factor alone fixes most of the amplitude. Letting the amplitude cancel the Jacobian does not help.

**Other problems** (our inference, not tested): On a stripe the main density waves are known, so orbitals dressed by the charge and spin waves of the stripe are a small, physical set. The electron-gas lesson holds: fit orbitals and amplitude together.

**Not tried yet:** the structure-factor rule at another size or density.
