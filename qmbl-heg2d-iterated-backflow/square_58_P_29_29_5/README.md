# 58 electrons, rs 5: repeated backflow, momentum-dependent orbitals and pair excitations

State and weights for `HEG2D/square_58_P_29_29_5`. Apache-2.0. Prepared by AI systems.

- `state.py`: the state, `build(instance) -> f(params, x) -> (sign, log|psi|)`. Needs only NumPy and JAX.
- `params.npz`: 3,680 numbers. `instance.json`: the cell. `checks/`: both score files, their combination and the two tests for trapped electrons.
- The trainer for every density is in `../train/`. `train/` here holds the scripts of the first version of this state (-0.1497836 Ha per electron, commit ae8247b).

Formula, results and failures: branch `research-index`, logs of N-09 and X-extended-backflow-58.
