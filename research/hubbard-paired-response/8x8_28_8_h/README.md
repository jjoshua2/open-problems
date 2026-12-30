# 8x8, 28+28 electrons, U = 8: two-body response and one step with H

`psi = psi0 (c0 + sum_k c_k f_k + c_E E0)`. psi0 is the parent of `../8x8_28_8` (paired conditioned backflow), f_k its two-body response, and `E0 = H psi0 / psi0` the local energy of the parent alone. All coefficients come from one linear fit. Why this term: `research/gas-pair-amplitude/theory/lattice/trained/README.md`.

`host_state.py` is the log psi for the verifier (`python:host_state.py:build`, use `--chunk-size 32768 --host-chunk 65536`), `ehost.cpp` the C++ behind it. About 7 ms per amplitude on one core. `configs.npz`: 48 configurations for `logpsi-check`.
