# 58 electrons, rs 1: repeated backflow, momentum-dependent orbitals and pair excitations

State and weights for `HEG2D/square_58_P_29_29_1`. Apache-2.0. Prepared by AI systems.

- `state.py`: the state, `build(instance) -> f(params, x) -> (sign, log|psi|)`. Needs only NumPy and JAX.
- `params.npz`: 3,680 numbers. `instance.json`: the cell. `checks/`: both score files, their combination and the two tests for trapped electrons.
- The trainer is in `../train/`: `lapx.py` holds the extended state with its hand-written Laplacian, `newt.py` the averaged Gauss-Newton steps, `screen.py` the test that says which extra terms would help.
