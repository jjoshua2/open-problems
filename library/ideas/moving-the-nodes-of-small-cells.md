---
title: Extra backflow, pairing and dressed orbitals for 14 and 26 electrons
state: works
models: HEG3D, HEG2D
formulas: moved-node-backflow-and-pairing
code: moved-node-evaluators, amplitude-and-node-optimizers
carries_to: Hubbard, tJ, Molecule
carry_tried: no
experiments: V-098, V-097, V-099, V-083, E-123, E-124, E-125, E-024, F-104, F-105, F-106, F-103, F-029, F-125, F-127, E-109
added: 2026-12-23, Claude
---

**The idea:** once the amplitude is good, the zeros of the determinant limit the energy. Add short-range backflow at several widths, displacements along density waves, a few empty shells in a pairing determinant, and orbitals dressed by density waves.

**Where it stands:** clear gains in 3D at 14 electrons at all densities and in 2D at 26 electrons. Width-resolved backflow gives most of it, pairing and dressing a little more. It only works as a joint refit. Single coefficients taken from notes or other cells lost badly. Tensor backflow gave a small gain at 3D 14 electrons, $r_s=30$ (V-082), and nothing elsewhere. A small diffusion pilot suggests that some energy is left at 14 electrons, $r_s=90$, without fixing how much (E-109). Upstream entries do not all carry these states yet (Q-01, Q-02).

**Other problems** (our inference, not tested): Small cells are where the sign structure limits the energy. The recipe is several backflow channels plus a few pairing terms, always refitted jointly. On Hubbard try a stripe determinant with a small pairing part added.

**Not tried yet:** the pairing and dressing terms at 54 electrons. The diffusion pilot with more walkers and longer projection (O-33).

**Changes**

- 2026-12-23, Hubbard: Q-01 confirmed the moved-node states against the current PR weights on fresh direct samples (log/2026-12-23-Q-01-Hubbard.md). Adding the PR #49 bispectrum on top of the moved-node rs 70 state gave only 0.98 ± 1.33 µHa/e more, so the two gains mostly overlap.
