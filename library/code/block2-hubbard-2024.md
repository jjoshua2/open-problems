---
title: block2, and its 2D Hubbard runs of 2024
kind: tensor network
origin: other
author: H. Zhai and others (Chan group)
link: https://github.com/hczhai/2d-hubbard-dmrg-2024/tree/8beb038
licence: GPL-3.0 (both the data repository and block2)
models: Hubbard, tJ, J1J2, Hchain
formulas:
tests: not looked at
experiments: E-129, O-43
added: 2026-12-23, Claude
---

**What it does:** block2 is a DMRG code with SU(2) spin symmetry, in C++ with a Python interface (`pip install block2`). The linked repository holds the input and output files of its Hubbard runs on open 4x4 to 8x16 lattices at $U=8$, which give six best variational rows.

**How to use it:** SU(2) symmetry stores fewer states for the same accuracy than the charge and $S_z$ symmetry in our TeNPy runs. yiannosste's accepted t-J and J1-J2 entries were made with it on 4 CPU cores in a few hours. The scidis 20-atom hydrogen chain (open pull request 58) used it too, so it is a proven route to our 22-atom chains (O-43).

**Limits:**
- GPL: use it as a tool and submit the resulting state. Don't copy source into our repository.
- An SU(2) state must be expanded to the $S^z$ basis before the verifier can read it.
- Its DMRG extrapolations are less certain than quoted. See [liu-2025](../papers/liu-2025.md).
