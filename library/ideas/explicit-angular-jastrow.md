---
title: Add three- and four-electron angular terms to the frozen base state
state: works
models: HEG2D, HEG3D
formulas: angular-neighbor-features-2d, cross-width-and-four-electron-features-2d, solid-harmonic-three-body-3d
code: angular-jastrow-features-2d, solid-harmonic-three-body-states-3d
carries_to: Hubbard, tJ, J1J2
carry_tried: no
experiments: V-067, V-068, V-069, E-112, F-130, E-094
added: 2026-12-23, Claude
---

**The idea:** the base state knows only pairs. Multiply it by a factor that sees the angles between neighbors, at $O(N^2)$ cost and with no change of the nodes. Every coefficient is linear, so one set of samples is enough for a fit.

**Where it stands:** it lowered most small cells it was tried on, most clearly with the added cross-width and four-electron terms (V-068) and with the split by spin (V-069). The blind terms alone were not always significant (V-067). Most scores are short runs. Two rules came out of it: leave out purely radial terms unless you rerun the compression screen, and fit 45 spin features and not 60. At 3D cells of 66 electrons and more the gain was small at $r_s=20$ and absent at $r_s=2$ ([#112](https://github.com/quantum-many-body-leaderboard/open-problems/pull/112), [#100](https://github.com/quantum-many-body-leaderboard/open-problems/pull/100), [#121](https://github.com/quantum-many-body-leaderboard/open-problems/pull/121), [#120](https://github.com/quantum-many-body-leaderboard/open-problems/pull/120), [#124](https://github.com/quantum-many-body-leaderboard/open-problems/pull/124)). These cells have no experiment ID.

**Not tried yet**
- 3D widths in units of $r_s$ in place of the cell, which would make the coefficients comparable between sizes.
- The three-body step for [#134](https://github.com/quantum-many-body-leaderboard/open-problems/pull/134), [#139](https://github.com/quantum-many-body-leaderboard/open-problems/pull/139). Their files hold zeros although the text describes a joint optimization.

**Other problems** (our inference, not tested): Three-site terms on a lattice: hole-spin-spin on bent and straight triples. Our t-J state already has four such numbers. They are linear, so one set of samples is enough for the fit.
