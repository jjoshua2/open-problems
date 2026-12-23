---
title: Penalize unbalanced neighbors with a three-electron field, after removing what the pair term already does
state: works
models: HEG2D, HEG3D
formulas: distinct-neighbor-field, projected-three-body-start, periodic-distance-and-gaussian-field
code: three-body-patch, mixed-outer-layer, heg-cpu-sampler
carries_to: Hubbard, tJ, J1J2
carry_tried: no
experiments: V-101, V-100, V-093, V-012, F-016, F-118, F-119, V-091, F-116, V-007, F-115, V-004, F-013, F-101, V-089, V-090, F-112, V-074, V-076, E-116, E-155, E-156, V-022, F-117, E-121
added: 2026-12-23, Claude
---

**The idea:** add $\lambda\sum_i\sum_{j\ne l}h_{ij}\cdot h_{il}$ to the log amplitude. It is the squared-gradient three-body term of Kwon and of Holzmann. Ours differs in two ways: smooth periodic fields with a sign change or a soft core, and a projection that takes out the part a pair Jastrow could do.

**Where it stands:** the most productive amplitude idea we have. It gave some of the largest gains on plain 2D and 3D parents, and richer radial shapes with cross terms added smaller gains on top. Two rules came out of it. Never add the raw field to a fitted parent (F-016, F-115, F-116). Never change the radial shape without refitting everything (F-013). The simple constants are good starting values and not laws (F-118).

**Other problems** (our inference, not tested): This is our best amplitude idea, so it is the first one to try elsewhere. Sum over neighbours a signed vector weight times the hole or doublon number, square it, and remove the part that the pair Jastrow can already do. Penalizing lopsided surroundings should matter near stripe edges.

**Not tried yet:** the full stack on 58 and 90 electrons (C-01). A size-consistent gate that does not lose energy: the per-electron version lost badly (F-117), and a higher-order global gate gained almost nothing (E-121).
