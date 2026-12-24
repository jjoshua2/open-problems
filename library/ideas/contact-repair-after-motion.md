---
title: Put the short-range Jastrow back at the output positions
state: mixed
models: HEG2D
formulas: pair-cusp-with-backflow
code: contact-cusp-probe
carries_to: HEG3D
carry_tried: no
experiments: E-054, E-057, E-066, F-034, F-068, F-097
added: 2026-12-23, Claude
---

**The idea:** a map stretches short distances, so the cusp ends up wrong. Subtract the short-range pair term at the input and add it at the output, and remove the like-spin backflow slope at contact.

**Where it stands:** with a width of a quarter of $r_s$ the radial part gives a small, repeated gain at low and intermediate density. It lost at $r_s=1$, and wider choices lost badly at 15. The gain comes mostly from ordinary distances. The exact contact fix works as intended and is worth almost nothing in energy. A locked width law $w=(r_s/15)^{3/4}\sqrt{r_s}$ (Muse, 2026-12-24, fresh 21P draws) saved 2.44/2.54 uHa/e at rs15 (reciprocal/spectral) and 1.89/0.23 at rs40; spectral rs40 is inconclusive (1.3 SE), and overshoot by sqrt(2) is catastrophic for spectral at both densities. One exponent for both families is not established; quarter-$r_s$ remains the safe spectral width.

**Other problems** (our inference, not tested): The same repair works in 3D with cusp values 1/2 and 1/4. Nothing to repair on a lattice.

**Not tried yet:** an energy for the patched backflow on fresh draws, and its effect on the largest local-energy values.
