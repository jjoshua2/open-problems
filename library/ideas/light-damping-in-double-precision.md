---
title: Very light damping in stochastic reconfiguration, solved in double precision
state: mixed
models: TFIsing, J1J2, HEG2D
formulas: stochastic-reconfiguration-step
code: ising-filter-jastrow-vmc, j1j2-filter-jastrow-vmc
experiments: Q-19, X-light-damping
carries_to: J1J2, Hubbard, tJ
carry_tried: partly
added: 2026-12-24, Claude
---

**The idea:** the usual shift of 1e-3 of the mean diagonal freezes the directions with small eigenvalues, and those hold most of what is left to gain once a state is already good. Lower it to 1e-6 and build and solve the matrix in double precision, starting from a state trained with the usual shift.

**Where it stands:** on the open 11x11 Ising lattice at h = 2.9 the energy variance fell from 0.033 to 0.0013 at the same number of parameters. Larger networks at the old shift did nothing. In single precision the factorisation fails at 1e-6. Momentum on top of it diverged. With it, a state of 3,121 parameters passes the listed energies on eight open 21x21 rows, and one of 1,150 parameters passes a convolutional network from 2024 on periodic 16x16 by 22 sigma.

**Not tried yet:** a start from scratch at 1e-6, or fewer samples than parameters at this shift. We had 2,048 to 4,096 samples for up to 3,121 parameters.

**Outside Ising, tested on 2026-12-24** ([log](../../log/2026-12-24-X-light-damping-Claude.md)): on a sampled J1-J2 state with a learned phase, open 10x10 at J2 = 0.6, a shift of 1e-4 to 1e-5 ends 0.0003 to 0.0006 per site lower than 1e-3 and saves about two thirds of the steps, and 1e-6 is unstable. On the 2D electron gas it does not help: a tenth of the usual shift changes nothing, a hundredth ends 11 ± 3 µHa per electron higher. Keep the usual shift there and use Newton steps with the measured curvature (X-soft-spin-waves).

**Not tested:** Hubbard and t-J. States with zeros have a noisier local energy, so start at 1e-4.
