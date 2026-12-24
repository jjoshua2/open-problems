---
title: Release inherited polarized nodes using projected localized spin orbitals
state: mixed
models: HEG2D, HEG3D
formulas: collinear-singlet-pencil, singlet-pencil-woodbury, crystal-density-mesh, normalized-spin-winding, signed-projection-bridge
code: projected-slater-kernel, site-assignment-spin-sampler, triangular-charge-fields, signed-crystal-comparisons
experiments: Q-06
carries_to: Hubbard
carry_tried: no
added: 2026-12-23, Codex
---

**The idea**

Project a collinear determinant of two distinct localized orbital sets onto a singlet. Preserve spin by applying coordinate-equivariant backflow and common charge correlations. The determinant projection can give finite amplitude at a zero of the polarized crystal. It complements [the winding approach](spin-singlets-from-a-polarized-state.md).

**Where it stands**

[Noncoincident crossings](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/data/released2.json) and raising tests confirm the mechanism. The independent 3D check supports improvement over the two historical references. In the triangular cells, the optimized projected stripe still trails the normalized winding and the equally refitted polarized crystal at 128. The energy difference does not isolate the effect of nodes.

**Next experiment**

Match optimization across the wider-domain states, assess overlap using both shifted orientations, and repeat the leading contrasts on independent chains. Inference for Hubbard would require site occupations, discrete translations and explicit permutation signs in the hopping estimator.
