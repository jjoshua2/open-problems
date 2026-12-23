---
title: Marvin-He/qmbl-mps: large TeNPy runs for open J1-J2
kind: tensor network
origin: other
author: marvin-he (GitHub account)
link: https://github.com/Marvin-He/qmbl-mps/tree/76d085d8d41fa7d25eeffd3a82b6ce8becfa5e32
licence: MIT for code, CC BY 4.0 for states (stated in the accepted entries; the repository page could not be opened)
models: J1J2
formulas:
tests: verifier contraction for each entry, in its log.txt
experiments: E-137
added: 2026-12-23, Claude
---

**What it does:** two-site DMRG with TeNPy on open J1-J2 lattices from 8x8 to 12x12, raising the bond dimension in steps to 2048 and keeping the environments on disk. Five best variational rows.

**How to use it:** the staged warm start and the on-disk environments are the way to go beyond bond dimension 512 in our own Ising runs. The 10x10 run took 50 core hours on a laptop with 24 GB of memory.

**Limits:** at this size the verifier contracts the energy but skips its sampling check, which needs more than its 8 GB limit.
