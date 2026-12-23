---
title: Predict energy changes from independent density-wave oscillators
state: mixed
models: HEG2D
formulas: collective-oscillator-costs, charge-shell-response-row, equal-variance-smoothing-width, motion-amplitude-interaction-law, ideal-shell-structure-factor, rpa-charge-jastrow-2d
code: collective-oscillator
carries_to: HEG3D, Hubbard
carry_tried: no
experiments: E-063, E-068, E-069, E-070, E-085, F-072, F-074, F-079
added: 2026-12-23, Claude
---

**The idea:** Treat each density wave as a Gaussian oscillator with the RPA width, push it through the map, and read off the cost of motion, amplitude and both.

**Where it stands:** It predicts the interaction and, very well, what a change of the charge shells does at fixed nodes: motion and amplitude trade off almost one for one. It cannot price the two costs themselves, and the net saving is a small rest that it gets wrong.

**Other problems** (our inference, not tested): In 3D the plasmon has a gap at long wavelength, so the width formula changes but the calculation stays. On Hubbard it could only price charge waves at weak U, because the doped stripe isn't a small oscillation.

**Not tried yet:** A second response direction for that rest, with its sign fixed before a new density (O-23). A spin-resolved pair response with published pair functions (O-22). A repeat of 29 electrons at r_s 8 (O-27).
