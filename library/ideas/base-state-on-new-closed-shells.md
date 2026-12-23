---
title: Carry the 36-parameter base state to cells nobody optimized
state: works
models: HEG2D, HEG3D
formulas: sjb-base-state, solid-harmonic-three-body-3d, angular-neighbor-features-2d
code: extended-sjb-numba-trainer, solid-harmonic-three-body-states-3d, angular-jastrow-features-2d
carries_to: Hubbard, tJ, Impurity, Hchain
carry_tried: no
experiments: V-071, F-056, V-051
added: 2026-12-23, Claude
---

**The idea:** many listed cells have only old reference energies. Take the nearest optimized base state, keep the pair shapes, run a few optimization steps at the new cell, submit.

**Where it stands:** it works as a first entry almost everywhere. In 2D: 26, 42, 57, 58, 69 and 74 electrons ([#66](https://github.com/quantum-many-body-leaderboard/open-problems/pull/66), [#74](https://github.com/quantum-many-body-leaderboard/open-problems/pull/74), [#130](https://github.com/quantum-many-body-leaderboard/open-problems/pull/130), [#135](https://github.com/quantum-many-body-leaderboard/open-problems/pull/135), [#142](https://github.com/quantum-many-body-leaderboard/open-problems/pull/142) and others). In 3D: 66, 114 and 162 cubic and 102, 178 and 226 fcc ([#99](https://github.com/quantum-many-body-leaderboard/open-problems/pull/99), [#100](https://github.com/quantum-many-body-leaderboard/open-problems/pull/100), [#121](https://github.com/quantum-many-body-leaderboard/open-problems/pull/121), [#126](https://github.com/quantum-many-body-leaderboard/open-problems/pull/126), [#127](https://github.com/quantum-many-body-leaderboard/open-problems/pull/127), [#128](https://github.com/quantum-many-body-leaderboard/open-problems/pull/128)). Most of these have no experiment ID, the PR text is the record. What decides success, as reported there:
- Keep shapes fixed in $r_s$ when the size changes, not in units of the cell.
- When the density goes up, start with half or three quarters of the old amplitude. The full amplitude did not equilibrate at $r_s=5$.
- States with the uncapped displacement term failed at large $N$ (F-056).

**Not tried yet**
- The base state on the large fcc cells at other densities than $r_s=2$.
- Fixing the like-spin contact slope during this step, with one constraint on the first two backflow numbers, see [pair-cusp-with-backflow](../formulas/pair-cusp-with-backflow.md). It matters most at small $r_s$, where these cells are.
- One published trainer for the 3D cells. Each group used its own unpublished script.

**Other problems** (our inference, not tested): Take the nearest optimized state, rebuild the determinant for the new cell and keep the correlation factors. The lattice test is 6x48 to 8x48 to 6x64 stripes: Jastrow numbers can be copied as functions of distance, the stripe orbitals must be rebuilt.
