---
title: Reuse a fitted Jastrow at another density without refitting
state: works
models: HEG2D
formulas: jastrow-density-transfer, rpa-jastrow-density-derivative, effective-time-density-scaling
code: cusp-carrier-density-transfer
carries_to: HEG3D, Hubbard
carry_tried: partly
experiments: E-055, E-056, E-165, F-064, E-017, F-058
added: 2026-12-23, Claude
---

**The idea:** at low density, smooth correlations grow with the square root of $r_s$, while the contact slope is fixed. Scale the two parts separately and leave the backflow alone.

**Where it stands:** a state built from fits at higher density matches separate fits at $r_s=30$ within the error bars at four sizes. The shape of the short-range part matters a lot: a first version with the same contact slope but a longer reach was much worse. One 42-electron run was flagged for slow mixing and repeated.

**Other problems** (partly tested, the rest is our inference): In 3D the long-range part scales with the root of rs in the same way. For Hubbard the matching control knob is U: scale the charge Jastrow by a weak-coupling formula, and refit the on-site part, since it plays the role of the cusp.

**Not tried yet:** one anchor for several sizes, and the like-spin contact patch as part of the transfer.
