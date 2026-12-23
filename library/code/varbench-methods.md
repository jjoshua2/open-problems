---
title: varbench/methods: scripts behind the VarBench data set
kind: analysis
origin: other
author: VarBench collaboration (10 contributors)
link: https://github.com/varbench/methods/tree/ed31bb0f7949cce5be9274bfa67a2d5e7d4383cc
licence: Apache-2.0 unless a file says otherwise (it includes a copy of mVMC, which is GPL)
models: TFIsing, Heisenberg, J1J2, tV, Hubbard, Impurity
formulas:
tests: none found
experiments: E-141, E-142, E-143, Q-07
added: 2026-12-23, Claude
---

**What it does:** one script per row of the data set, plus the programs they call: NetKet networks, ITensor DMRG in Julia, mVMC, exact diagonalisation, fork tensor product states and quantum circuits. 104 current best variational rows trace back to it, the most of any repository: 40 Hubbard, 21 J1-J2, 14 t-V, 12 impurity, 11 Heisenberg and 6 Ising.

**How to use it:** look up `scripts/<model>/<instance>/` to see exactly how a listed value was made. The impurity scripts are where the bath parameters and orbital conventions of our TB-DMFT cells come from. The 6x48 Hubbard stripe scripts are the closest public relative of our 8x48 state.

**Limits:**
- Last changed in August 2024, with versions pinned for that time.
- The impurity scripts call the fork tensor product solver. That solver's own source and licence were not checked.
