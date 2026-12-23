---
title: Build a total-spin singlet on the nodes of a polarized state
state: mixed
models: HEG2D, HEG3D
formulas: singlet-projection-energy, spin-angle-and-stiffness, translation-projected-energy
code: singlet-projection
carries_to: Hubbard, J1J2, tJ
carry_tried: no
experiments: V-001, E-001, F-001, F-002, V-072, F-109, E-006, E-007, E-146, E-147, E-148, F-137, F-008
added: 2026-12-23, Claude
---

**The idea:** near melting our polarized trial is lower than our balanced one, while published diffusion work finds no stable polarized fluid. That points to a weak balanced trial. So take the polarized state, give each electron a slowly turning spin, and project on total spin zero. The cost is a small spin kinetic energy.

**Where it stands:** at 128 electrons it recovers about half of the gap for the fluid (V-001). For the crystal the cost drops further when the angle follows the lattice (E-001). It stays above its polarized parent. In 3D at 54 electrons it loses clearly to the two-sublattice crystal (V-072). The projection is exact and needs no spin sampling. The state keeps all zeros of the polarized parent, and that is now the limit. Short-wave spin patterns on the same zeros cost far more (F-109). A pairing determinant with exact spin is not better, because one shared cusp cannot serve both spin channels (E-007).

**Other problems** (our inference, not tested): Projecting an ordered state on total spin zero is general, and a stripe determinant breaks that symmetry. It should help small cells most. The rotating-spin starting state matches a spiral order.

**Not tried yet:** letting opposite spins pass through each other in a spin-pure localized state (Q-06). A pairing form with separate cusps for singlet and triplet pairs (O-02). Winding at a fixed physical wavevector (O-03).
