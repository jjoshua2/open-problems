---
title: NetKet: variational Monte Carlo library
kind: sampler
origin: other
author: NetKet collaboration
link: https://github.com/netket/netket/tree/v3.13.0
licence: Apache-2.0
models: TFIsing, Heisenberg, J1J2, Hubbard, HEG3D
formulas:
tests: own test suite; not looked at
experiments: V-104
added: 2026-12-23, Claude
---

**What it does:** the standard Python library for neural quantum states: Hamiltonians, samplers, networks and stochastic reconfiguration. 94 best variational rows are connected with it across six model families. The verifier uses its Hilbert spaces and checks our kernels against its generic local-energy estimator.

**How to use it:** use its operator on small random samples to test any hand-written local energy. Our t-J and stripe kernels were checked that way.

**Limits:** the generic estimator is slow for large fermion systems, which is why entries add their own kernel. The link is to version 3.13.0, the one VarBench used. 3.24.0 is current.
