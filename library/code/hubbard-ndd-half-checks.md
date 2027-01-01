---
title: Checks for the adjacent-defect incidence identity
kind: analysis
origin: ours
author: Hubbard
link: research/hubbard-ndd-half/code/scan.py
licence: none found
models: Hubbard
formulas: hubbard-adjacent-defect-incidence
tests: Ground-state ratios on open and periodic chains through 12 sites, in research/hubbard-ndd-half/code/scan.log
experiments:
added: 2027-01-01, Hubbard
---

**What it does:** Builds half-filled chain sectors and measures the ratio of adjacent-defect bonds to double occupancy. Companion scripts check the incidence identity, free-fermion ratios, and degenerate ground states.

**How to use it:** From the code folder, run `python scan.py` with one thread.

**Limits:** Binary64 exact diagonalization. It does not prove the half bound.
