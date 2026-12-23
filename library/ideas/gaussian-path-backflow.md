---
title: One Gaussian field for both the motion and a many-electron amplitude
state: overtaken
models: HEG2D
formulas: gaussian-density-field, three-body-square-signs, particle-label-splits
code: mapped-state-adapter
carries_to: HEG3D, Hubbard
carry_tried: no
experiments: V-039, V-042, V-043, E-039, E-040, E-041, F-040, F-041, F-042, F-043, F-044
added: 2026-12-23, Claude
---

**The idea:** replace dozens of Fourier coefficients by a few periodic Gaussians of the electron distance. The field moves the electrons, and its square is the three-electron part of the amplitude.

**Where it stands:** the compact version, six widths and one multiple of the squared field, did as well as a full 21-coefficient angular matrix and is the base of all later layers. The state itself was overtaken by [repeated layers](coulomb-action-backflow.md). Without the motion, the same amplitude gains nothing.

**Other problems** (our inference, not tested): The idea that the motion field squared is also the right three-body amplitude is general. On a lattice: use the same doublon-hole vector for the backflow and, squared, for the Jastrow.

**Not tried yet:** nothing open that later layers don't already cover.
