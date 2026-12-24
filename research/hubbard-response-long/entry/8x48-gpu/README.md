# The 8x48 response state on a GPU

Same wave function and same parameter file as `../8x48/` (`state.npz`), with a second evaluation in JAX for hosts with a GPU.

- `host_state.py:build` is the entry point. Where JAX sees a GPU it uses `jax_host.py`, after four configurations have agreed with the C++; otherwise, or if that fails, it uses `fast_host.cpp` on all CPU cores. `QMBL_STATE_BACKEND=jax` or `cpp` picks one.
- `jax_host.py` keeps T = Phi W^-1, b T and Q = g - T R g of each chain on the device. A move is a change of rank 24 at most, so a sampler step needs no determinant of the 352 electrons. Connected configurations are found by their common parent and evaluated from the parent's matrices, 1,024 at a time. Everything is double precision.
- The matrices stay between calls. The verifier's `adapters/README.md` asks for no state between calls; the value does not depend on it beyond rounding (at most about 2e-10 in log psi in our tests, and the verifier's own repeat test allows 1e-8 relative). The C++ version and the listed 6x48 entries of alkaplan (cached rank-k updates in CuPy) work the same way.

Tests, all on a CPU because we have no GPU to test on:

- 48 configurations of the entry, `op_verify.py logpsi-check`: largest difference 1.4e-12 (`lpcheck_jax.txt`).
- 752 connected configurations of three parents against the C++: 2.3e-13 (`test_jax.py conn`). 6 Markov chains over 500 steps: 2.7e-10 at most, about as much rounding in either code.
- Inside the verifier with 8 chains and the same seed (`test_in_verifier.py`): identical chains, local energies equal to 2.2e-10 relative.

Cost per compiled operation counts (`cost.py`): 5.1 Gflop and 4.7 GB of memory traffic for a sampler step of 64 chains, 2.1 Gflop and 8.9 GB for 1,024 connected configurations, about 4 GB of device memory. With 1 TB/s and the verifier's own time per step of a few milliseconds this gives about 2 to 3.5 hours for a full measurement on an A100. That is an estimate, not a timing.
