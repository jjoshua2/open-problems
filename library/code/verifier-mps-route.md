---
title: Official verifier: exact energy of a matrix product state file
kind: verifier
origin: other
author: QMBL (quantum-many-body-leaderboard)
link: https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/mps.py
licence: Apache-2.0
models: TFIsing, J1J2, Heisenberg, Hubbard, tJ
formulas: mps-energy-and-truncation-error
tests: MPO of Ising 3x3, Hubbard 2x3 and t-J 2x3 equal to own operators (exact), contraction run on 4x4 Ising, by Claude 2026-12-23
experiments: E-137, E-141, E-176
added: 2026-12-23, Claude
---

**What it does:** reads tensors from an HDF5 file, builds the Hamiltonian itself in your site order and contracts the energy. No sampling, no error bar.

**How to use it:** write the file with `adapters/mps_tenpy.py` or `mps_numpy.py`, run `op_verify.py mps-score` with two seeds, then `combine`. Put your own energy into the file: it is the only check of a wrong site order or fermion sign.

`build_mpo`, `contract` and `amplitudes` need numpy only. They are a handy independent check for any small tensor network.

**Limits:**

- **Impurity instances are refused** in the current version (v1.14.2). Our entries [#82](https://github.com/quantum-many-body-leaderboard/open-problems/pull/82), [#84](https://github.com/quantum-many-body-leaderboard/open-problems/pull/84) and [#119](https://github.com/quantum-many-body-leaderboard/open-problems/pull/119) can't be re-measured until our patch, [verifier #3](https://github.com/quantum-many-body-leaderboard/verifier/pull/3), is merged (E-176).
- Hydrogen in a Gaussian basis is refused too.
- Cost at bond dimension 1024 on an 8-wide cylinder: about 1 to 2 minutes on 8 cores by the authors' figures. The variance is skipped when it needs over 24 GB.

**Where:** [format](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/MPS_FORMAT.md), [refusals](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/mps.py#L46-L58), [gates](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/mps.py#L598-L702).
