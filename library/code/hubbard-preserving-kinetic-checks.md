---
title: Checks for the Hubbard preserving-kinetic sign gauge and degree identities
kind: analysis
origin: ours
author: Hubbard
link: research/hubbard-preserving-defect-bound/code/verify_main.py
licence: none found
models: Hubbard
formulas: hubbard-preserving-kinetic-sign-gauge
tests: Sparse checks on O4, P4, O6, P6, O8, P8, P10 and O10; gauge residuals 0 and degree-identity residuals 0. Output in research/hubbard-preserving-defect-bound/code/verify_main.log
experiments:
added: 2027-01-01, Hubbard
---

**What it does:** Builds the half-filled chain basis, applies the onsite sign gauge, and checks that preserving hops flip sign while changing hops do not. It also checks the degree identities against double occupancy and adjacent-defect bonds, and reports ground-state ratios.

**How to use it:** From the code folder, run `python verify_main.py` with one thread. It imports `sectors.py` from the same folder.

**Limits:** Binary64 exact diagonalization. The identities are configuration checks, not an interval certificate. It does not prove `<N_dd> >= <D>/2`.
