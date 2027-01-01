---
title: Checks for the Hubbard preserving-kinetic bond channel weights
kind: analysis
origin: ours
author: Hubbard
link: research/hubbard-preserving-bond-half/code/verify_bond.py
licence: none found
models: Hubbard
formulas: hubbard-preserving-bond-channel
tests: Identity residuals at most 2e-16 on seven chains, and free-fermion formula agreement to 1e-12. Output in research/hubbard-preserving-bond-half/code/verify_bond.log
experiments:
added: 2027-01-01, Hubbard
---

**What it does:** Builds the half-filled chain basis and two-site reduced density matrices, splits each bond into antisymmetric channel, symmetric channel and two-defect weights, and checks |k_b| = A - S. It also compares the U=0 bond kinetic energy with the free-fermion formula.

**How to use it:** From the code folder, run `python verify_bond.py` with one thread. It imports `sectors.py` and `rdm.py` from the same folder.

**Limits:** Binary64 exact diagonalization. The identities are numerical checks, not an interval certificate. It does not prove the interacting bond inequality. The periodic seam can reverse the local sign, so bond ratios use absolute values.
