---
title: Very light damping in stochastic reconfiguration, solved in double precision
state: works
models: TFIsing
formulas: stochastic-reconfiguration-step
code: ising-filter-jastrow-vmc
experiments: Q-19
carries_to: J1J2, Hubbard, tJ, HEG2D, HEG3D
carry_tried: no
added: 2026-12-24, Claude
---

**The idea:** the usual shift of 1e-3 of the mean diagonal freezes the directions with small eigenvalues, and those hold most of what is left to gain once a state is already good. Lower it to 1e-6 and build and solve the matrix in double precision, starting from a state trained with the usual shift.

**Where it stands:** on the open 11x11 Ising lattice at h = 2.9 the energy variance fell from 0.033 to 0.0013 at the same number of parameters. Larger networks at the old shift did nothing. In single precision the factorisation fails at 1e-6. Momentum on top of it diverged. With it, a state of 3,121 parameters passes the listed energies on eight open 21x21 rows, and one of 1,150 parameters passes a convolutional network from 2024 on periodic 16x16 by 22 sigma.

**Not tried yet:** a start from scratch at 1e-6, or fewer samples than parameters at this shift. We had 2,048 to 4,096 samples for up to 3,121 parameters.

**Other problems** (our inference, not tested): any trainer here that uses a shift of 1e-3 or more with a few thousand parameters. For fermions the local energy has fat tails near the nodes, so the noise in the small directions is larger, and the shift can probably not go as low.
