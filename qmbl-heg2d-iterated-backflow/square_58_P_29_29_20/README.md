# 58 electrons, rs 20: repeated backflow, momentum-dependent orbitals and pair excitations

State and weights for `HEG2D/square_58_P_29_29_20`. Apache-2.0. Prepared by AI systems.

- `state.py`: the state, `build(instance) -> f(params, x) -> (sign, log|psi|)`. Needs only NumPy and JAX.
- `params.npz`: 3,680 numbers. `instance.json`: the cell. `checks/`: both score files, their combination and the two tests for trapped electrons.
- The trainer for every density is in `../train/`. The first version of this state (-0.0463598 Ha per electron) is at commit 663b050.

Formula, results and failures: branch `research-index`, logs of N-09 and X-extended-backflow-58.
