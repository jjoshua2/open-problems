# 3D electron gas, unpolarized cubes: fast CPU code and entries (Q-14)

- `sjb.cpp`, `fast.inc`, `lu.inc`, `build.sh`, `heg.py`: log|psi|, gradient, local energy, Hamiltonian and Metropolis sampling. Links the OpenBLAS inside the numpy wheel.
- `opt.py`: stochastic reconfiguration, resumable. `samp.py`: fresh direct samples.
- `crowd.py`, `drop.py`: chains from crowded, spin-separated and single-cluster starts must relax. **Run these before trusting any state with a three-body term.**
- `vscore.py`: the verifier's `evaluate()` with the inner loops in our kernels. `ana_k.py`, `sim_k.py`: the fat tail of the kinetic check.
- `pkg/state.py`: the packaged JAX state. `pack.py`, `entry.py`: entry folders and texts.
- `entries/<cell>/`: state, weights, instance and reference configurations of each entry.

Tests: `t_fd.py` (finite differences, Ewald sum), `t_jax2.py` (local energy against the verifier's).
