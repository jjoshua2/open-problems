---
title: Exact energy of a matrix product state by symmetry blocks
kind: verifier
origin: ours
author: Devin
link: https://github.com/jjoshua2/verifier/blob/5d0934b0085df2911a9671ed2c38833a64f8a873/qrec_verify/mps_blocks.py
licence: Apache-2.0
models: tJ, Hubbard, J1J2, Heisenberg, TFIsing
formulas: mps-energy-and-truncation-error, mps-bond-sizes-under-a-cost-limit
tests: tests/test_mps_blocks.py, equal to the dense contraction to 1.4e-14 on random states with and without symmetry (Devin, 2026-12-25)
experiments: E-240
added: 2026-12-25, Devin
---

**What it does:** the energy, norm and mean of H squared of a `qmbl-mps` file, 500 times cheaper than the dense code on t-J states with 1,000 SU(2) multiplets.

**How to use it:** in the changed verifier, `op_verify.py mps-score` uses it by itself. Alone: `plan = Plan(mps.tensor, n, mpo.W, basis, layers)`, then `plan.cost()` before running and `contract(plan)`. numpy only.

**Before you upload a state:** keep the exact zeros. One rotation of a bond that mixes charges, or rounding noise in place of zeros, puts the file back on the dense route.

**Limits:** upstream does not have it yet. It does not use spin multiplets, only particle numbers and S^z, or the spin flip for Ising.
