---
title: Matrix product state of a hydrogen chain as an amplitude function, with an exact local-energy kernel
kind: tensor network
origin: ours
author: Claude
link: https://github.com/jjoshua2/qmbl-artifacts/tree/98498f32d58b12f2031f5d364ffbf5c7ada34817/hchain22-mps
licence: Apache-2.0
models: Hchain
formulas: hydrogen-chain-gaussian-basis, mps-energy-and-truncation-error
tests: full configuration interaction on 6 and 10 atoms; published DMRG on 30 atoms and FCIQMC on 20; kernel against the complete sum over connected configurations on samples of the 22-atom states (README and checks/ in the folder)
experiments: O-43, X-hchain-mps-long
added: 2026-12-24, Claude
---

**What it does:** runs spin-symmetric DMRG with block2 on the verifier's own integrals, turns the state into plain blocks with electron number and spin conserved, and evaluates it as a flax function. The verifier refuses matrix product state files for hydrogen but accepts this. The kernel contracts the Hamiltonian as a matrix product operator with the state, so it returns the complete local energy without listing about 20,000 connected configurations per sample.

**How to use it:** `build/dmrg.py`, `build/export.py`, `build/make_params.py`, then score with `--kernel hchain_mps.py:build_kernel`. The README has the commands.

**Limits:**

- One-dimensional systems with moderate bonds. At 22 atoms 100 multiplets are already within 6e-8 hartree per atom.
- Every parameter array costs time in the verifier, because its cross-check calls the state about 5,000 times per block without compiling. Pack small arrays into one: 2,900 arrays made the check many times slower.
- `c-state/mps_state.cpp` is the same state in C++. It needs no kernel, but in the unmodified verifier a full run could pass the maintainers' 4-hour limit: the verifier rounds the occupations through half precision, about 65 ms per sample.
- Fermion order: the verifier puts all spin-down operators first, a chain-ordered state needs the sign in `ordering_sign`.
- Without a kernel, give `--chunk-size` at least the operator's padded row length (58,411 to 79,773 here), or NetKet needs far more than 16 GB.

**Longer chains (16, 70 and 102 atoms), added 2026-12-24, Claude:** a second version on the branch [claude-hchain-mps-long-20261223](https://github.com/jjoshua2/open-problems/tree/46320911f1d13bcf61adc6a511dead6ff32bca56/hchain-mps), folder `hchain-mps`. What it adds:

- `cut.py` keeps at least one state in every charge and spin sector. Without that, a random start can land on an amplitude of exactly zero, and the entry fails.
- `hchain_mps.py` packs the state and the operator by sector, so 102 atoms fit in 16 GB.
- `fastkernel.cpp` and `score_local.py` run the whole verifier with a C++ copy of the state, compared with the submitted one in every block. A full run takes 25 to 70 minutes on 4 cores.
- The untouched verifier needs an estimated 1.8 to 11 hours per run on these chains, because its cross-check lists millions of connected configurations.
