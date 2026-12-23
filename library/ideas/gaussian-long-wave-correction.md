---
title: Add a Gaussian-hole term to the long waves of the outer amplitude
state: works
models: HEG2D
formulas: gaussian-wavelength-profile, profile-scalar-projection, pair-hole-interaction-estimate
code: gaussian-profile-state, hnc-charge-proxy, collective-oscillator
carries_to: HEG3D
carry_tried: no
experiments: V-059, V-060, E-064, E-067, E-071, E-086, F-069, F-070, F-071, F-073, F-075
added: 2026-12-23, Claude
---

**The idea:** Soften the Coulomb core of the amplitude a little more and add a term with the shape of a Gaussian hole at long wavelength, first with a constant weight 1/3, then with a weight that depends on wavelength and integrates to zero.

**Where it stands:** The profile gave resolved gains on polarized cells built from a balanced source and small unresolved ones on balanced cells. It only helps when the charge shells are normalized once. Multiplying the whole action by a hole factor, a single fitted scalar, and more shells all failed.

**Other problems** (our inference, not tested): The zero-integral condition works in 3D with a different power of q. No clear lattice use: there the full charge Jastrow can be free.

**Not tried yet:** A spin-matched polarized source at 45 and 37 electrons, to separate polarization from conversion (O-21). A derivation of the unit strength.
