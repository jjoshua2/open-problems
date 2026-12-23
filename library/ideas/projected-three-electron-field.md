---
title: Penalize unbalanced neighbors with a three-electron field, after removing what the pair term already does
state: works
models: HEG2D, HEG3D
formulas: distinct-neighbor-field, projected-three-body-start, periodic-distance-and-gaussian-field
code: three-body-patch, mixed-outer-layer, heg-cpu-sampler
carries_to: Hubbard, tJ, J1J2
carry_tried: yes
experiments: V-101, V-100, V-093, V-012, F-016, F-118, F-119, V-091, F-116, V-007, F-115, V-004, F-013, F-101, V-089, V-090, F-112, V-074, V-076, E-116, E-155, E-156, V-022, F-117, E-121, N-10
added: 2026-12-23, Claude
---

**The idea:** add $\lambda\sum_i\sum_{j\ne l}h_{ij}\cdot h_{il}$ to the log amplitude. It is the squared-gradient three-body term of Kwon and of Holzmann. Ours differs in two ways: smooth periodic fields with a sign change or a soft core, and a projection that takes out the part a pair Jastrow could do.

**Where it stands:** the most productive amplitude idea we have. It gave some of the largest gains on plain 2D and 3D parents, and richer radial shapes with cross terms added smaller gains on top. Two rules came out of it. Never add the raw field to a fitted parent (F-016, F-115, F-116). Never change the radial shape without refitting everything (F-013). The simple constants are good starting values and not laws (F-118).

**Other problems, tested on Hubbard (N-10):** the direct copy adds nothing there. A wider family built from it helps a little on top of backflow, and most of that comes from counts, not directions. Numbers in [the log](../../log/2026-12-23-N-10-CLAUDE.md), formula in [lattice-three-site-factors](../formulas/lattice-three-site-factors.md). Not tested on t-J or J1-J2.

**Not tried yet:** the full stack on 58 and 90 electrons (C-01). A size-consistent gate that does not lose energy: the per-electron version lost badly (F-117), and a higher-order global gate gained almost nothing (E-121).

**Changes:** 2026-12-23, Claude: Hubbard test added.
2026-12-23, Hubbard: C-01 tried, [log](../../log/2026-12-23-C-01-Hubbard.md). At 58e the half-scale no-fit three-electron patch gives -31877.59 +- 4.10 on our verifier run, 35.4 +- 6.6 below PR #74, and the transferred stack adds no resolved gain. At 90e only reweighting on an unequilibrated baseline walk exists, and the 90e verifier run was killed by the OOM killer.
