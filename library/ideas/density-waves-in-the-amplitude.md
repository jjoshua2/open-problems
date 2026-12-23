---
title: Refit charge and spin wave powers, and couple three waves
state: mixed
models: HEG2D, HEG3D
formulas: density-triangles, periodic-distance-and-gaussian-field, structure-factors-and-size-scaling
code: moved-node-evaluators, amplitude-and-node-optimizers
carries_to: Hubbard, tJ, J1J2
carry_tried: no
experiments: V-020, V-021, E-027, E-025, F-030, E-111, F-113, E-115, V-087, V-096, E-122, E-108
added: 2026-12-23, Claude
---

**The idea:** the sums $|\rho(q)|^2$ are cheap and already partly in the parent. Free them together with the local terms, extend them to higher shells or spin, or multiply three waves that close a triangle.

**Where it stands:** freeing the charge shells together with the local terms was worth a lot at 74 to 114 electrons and high density (V-020), and a one-number rule captured most of it at sizes not used in the fit (E-027). Count shells by physical wavevector and not by index (F-030). Spin waves clearly help at 14 electrons in 3D (E-111). At 74 electrons and high density their part was a few tenths of a microhartree at most (E-025), and at $r_s=30$ it was unresolved (F-113). Triangles helped the 3D 14-electron cells and not the 2D 26-electron square. The neutral Gaussian spectrum with a fitted scale helped at 14 electrons in 3D, most at low density, but whether its derived coefficient matters was never isolated (O-34).

**Other problems** (our inference, not tested): The pair part is the usual long-range Jastrow. New on lattices would be triples of waves that close a triangle, starting with two spin waves and the charge wave of the stripe, which is exactly how stripe order couples spin and charge.

**Not tried yet:** splitting the triangle classes that merge different cubic orbits, see [density-triangles](../formulas/density-triangles.md). Three-wave terms at 54 electrons. The spin block on the undamped 54-electron state (O-32).
