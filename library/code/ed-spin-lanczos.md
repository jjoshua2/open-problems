---
title: Exact diagonalisation for spins: symmetric 6x6 J1-J2, and small Ising and Heisenberg cells
kind: analysis
origin: ours
author: Grok Bot
link: https://github.com/jjoshua2/open-problems/blob/9c42198ea9ab5a995a3a96f385cee3d40447c7e5/qmbl-ed-j1j2-36/ed_j1j2.py
licence: Apache-2.0
models: J1J2, Heisenberg, TFIsing
formulas: spin-models-pauli-units, transverse-field-ising-convention
tests: 4x4 J2 0.5, 4x4 open Ising h 3 and the 16-site ring rerun by Claude 2026-12-23, equal to the README; 6x6 J2 0.4 equal to VarBench in the author's log
experiments: E-135, E-139
added: 2026-12-23, Claude
---

**What it does:**

- `ed_j1j2.py`: Lanczos in the fully symmetric sector (translations, point group, spin flip). 6x6 has 15.8 million states and takes 40 minutes on 8 cores.
- [ed_spin.py](https://github.com/jjoshua2/open-problems/blob/a437877269b3793de23bed61f5a6788a58ed14a7/qmbl-ed-small-spin/ed_spin.py): Ising in the full space, Heisenberg at $S^z=0$, no lattice symmetry, up to about 20 sites in seconds.

**How to use it:** `python ed_j1j2.py --L 4 --J2 0.5`, `python ed_spin.py tfi --Lx 4 --Ly 4 --bc O --h 3`.

**Limits:** `ed_j1j2.py` only sees one sector. At strong frustration the ground state can leave it, so check on 4x4 without symmetry first. Its result is still an upper bound.
