# 3D electron gas, fcc cells (index item Q-15)

Slater-Jastrow-backflow states with a three-body factor for the fcc simulation cells of 130 to 274 electrons, any spin polarization. CPU only. The code extends `research/heg3d-cubes/claude-q14` (branch `claude-q14-cubes-20261223`).

- `sjb.cpp`, `build.sh`: kernels (value, gradient, local energy, Hamiltonian and Metropolis moves, incremental one-electron moves).
- `heg.py`: cells, shells, parameters, transfer between sizes, cells and densities. `picks.json` (from `mkpicks.py`): which +-k pairs fill an open shell.
- `opt.py`: stochastic reconfiguration. `samp.py`: fresh direct samples. `vscore.py`: the verifier's `evaluate()` with the sampler and local energy in our kernels.
- `pkg/state.py`: the JAX state for the verifier. `pack.py` makes an entry folder.
- `t_all.py`, `t_jax.py`, `t_hf.py`, `t_fast.py`: checks against finite differences, the verifier's Ewald sum and local energy, and the exact Hartree-Fock kinetic energy.
