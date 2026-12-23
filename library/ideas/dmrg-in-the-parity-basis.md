---
title: Solve the 2D Ising model in the basis where parity is diagonal, then rotate back
state: works
models: TFIsing
formulas: transverse-field-ising-convention, mps-energy-and-truncation-error, combining-two-measurements
code: dmrg-ising-parity-basis, verifier-mps-route
carries_to: Hubbard, tJ, Impurity, J1J2
carry_tried: no
experiments: E-137
added: 2026-12-23, Claude
---

**The idea:** the verifier wants the basis where the coupling is diagonal, but DMRG can only use the parity there after a rotation. Solve in the other basis with parity conserved (smaller blocks), then rotate each site. Nothing is lost.

**Where it stands:** below the best variational row on all five open squares tried. Four gains are clear of the baseline's printed digits, the 11x11 one at field 3 is not. Each was run at one bond dimension only.

**Other problems** (our inference, not tested): Solve in the basis that has the most conserved numbers, then rotate to the basis the verifier wants. For Hubbard that means parity or full spin symmetry. On impurities, check first that the rotation keeps the bond dimension small.

**Not tried yet:**

- a second bond dimension per cell, to see how far from exact we are. Cheap at 8x8,
- 12x12 and larger. On 11x11 at field 3 a better state may fall below the projected row, and MPS runs can't then be marked claim ready: ask upstream first,
- averaging over the lattice symmetries.
