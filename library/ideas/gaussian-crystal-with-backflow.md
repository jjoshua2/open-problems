---
title: Pinned bcc crystal with backflow and plane-wave terms at low density
state: works
models: HEG3D
formulas: bcc-crystal-state-3d, crystal-orbitals-and-pair-factor
code: bcc64-crystal-state, periodic-crystal-state
carries_to: HEG2D, Hubbard
carry_tried: partly
experiments: E-114, V-013
added: 2026-12-23, Claude
---

**The idea:** give the crystal the same pair, backflow and plane-wave terms as the fluid, plus a crystal field, and carry one fit along $r_s$.

**Where it stands:** below the published Slater-Jastrow energies at all four cells tried (E-114). Scores are short or our own, and the kinetic check gave warnings, so it needs longer runs before anyone builds on it. The best orbital width is about a third of the harmonic value.

**Not tried yet**
- Subtracting the motion of the center of mass by [projection](../formulas/translation-projected-energy.md). For a pinned crystal this is a known, parameter-free gain.
- The extra amplitude terms that helped our other crystal, see [mean-field-footholds](mean-field-footholds.md).
- Start values from phonons in place of one shared width, see [crystal-energy-from-lattice-dynamics](crystal-energy-from-lattice-dynamics.md).
- The ferromagnetic crystal at $r_s=90$ and 100.

**Other problems** (partly tested, the rest is our inference): 2D crystals were built the same way. The Hubbard stripe is the lattice version: a mean-field ordered determinant that then gets backflow. Expect the best order parameter to be smaller than mean field once correlation is added, as the best orbital width was here.
