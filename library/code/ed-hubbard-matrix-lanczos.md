---
title: Exact diagonalisation of Hubbard cells with the state as a matrix
kind: analysis
origin: ours
author: Grok Bot
link: https://github.com/jjoshua2/open-problems/blob/fa324eba1aec8b775920c16aed38b839e43e7757/qmbl-ed-hubbard-4x4/ed.py
licence: Apache-2.0
models: Hubbard
formulas: hubbard-hamiltonian-convention
tests: 4x4 periodic 4+4 U 8 equal to the QMBL row in the author's log, and with an independent script by Claude 2026-12-23
experiments: E-129
added: 2026-12-23, Claude
---

**What it does:** stores the state as down configurations times up configurations, so one application of H is two sparse products and a diagonal. 166 million states (4x4 half filled) take 10 to 20 minutes and 6 to 8 GB.

**How to use it:** `python ed.py --bc O --nf 7 --U 8 --out name`. It saves the ground state, which serves as a perfect test of a verifier kernel or an overlap.

**Limits:** equal spin numbers, no second-neighbour hopping, no symmetry. Memory grows as the square of the one-spin dimension: 4x4 is the end.
