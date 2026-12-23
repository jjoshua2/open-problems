---
title: TeNPy: tensor networks in Python
kind: tensor network
origin: other
author: J. Hauschild, F. Pollmann and others
link: https://github.com/tenpy/tenpy
licence: Apache-2.0
models: TFIsing, J1J2, Impurity, Hubbard
formulas:
tests: own test suite; not looked at
experiments: E-137, E-141, E-142, E-143
added: 2026-12-23, Claude
---

**What it does:** DMRG and matrix product states with conserved charges, in Python (`pip install physics-tenpy`, version 1.1.1). All our own DMRG entries (impurity and Ising) and marvin-he's accepted J1-J2 entries use it.

**How to use it:** the default for a new DMRG run here. Convert the result to the verifier's file format, then compare its energy with `op_verify.py mps-score`.

**Limits:** abelian symmetries only in version 1, so it needs larger bond dimensions than an SU(2) code such as [block2](block2-hubbard-2024.md) for spin-symmetric models.
