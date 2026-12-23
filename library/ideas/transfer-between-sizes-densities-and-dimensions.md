---
title: Carry corrections to another size, density or dimension
state: mixed
models: HEG2D, HEG3D
formulas: projected-three-body-start, moved-node-backflow-and-pairing, distinct-neighbor-field
code: three-body-patch, moved-node-evaluators, amplitude-and-node-optimizers
carries_to: Hubbard, tJ, J1J2
carry_tried: no
experiments: V-019, V-086, F-108, F-032, E-029, F-033, F-107, E-110, E-117, E-028, E-017, E-015, F-129, F-128
added: 2026-12-23, Claude
---

**The idea:** fit once on a small or neighboring system and reuse. Tried between 2D and 3D, 14 to 128 electrons, and $r_s$ 10 to 100.

**Where it stands:** what transfers is the **form** and the **shape**, with a few numbers refitted on the target.

| Works | Fails |
|---|---|
| linear interpolation in $r_s$ or $\sqrt{r_s}$ between fitted neighbors | one power of density for the whole correction |
| copying the field, then projecting on target geometry | copying the raw field to another dimension |
| starting backflow from another cell shape at the same scaled distance | copying the full node vector between 2D and 3D |

A matched 2D donor beat a 3D donor in 13 of 16 cells in 2D (E-029).

**Other problems** (our inference, not tested): This page holds the general rule that our own tests support: carry over the form and the shape, refit a few numbers on the target, and never copy raw coefficients. Assume the same between models until a test says otherwise.

**Not tried yet:** transfer of the newest mixed fields to sizes other than 74 and 114.

Related: [size-transfer-of-layers](size-transfer-of-layers.md), [density-transfer-of-fitted-states](density-transfer-of-fitted-states.md).
