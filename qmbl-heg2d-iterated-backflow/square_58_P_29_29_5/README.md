# 58 electrons, rs 5: repeated backflow with three-electron terms

State and weights for `HEG2D/square_58_P_29_29_5`. Apache-2.0. Prepared by AI systems.

- `state.py`: the state, `build(instance) -> f(params, x) -> (sign, log|psi|)`. Needs only NumPy and JAX.
- `params.npz`: 3,108 numbers. `instance.json`: the cell.
- `train/`: the CPU trainer, the search for stuck chains, and a wrapper that runs the official verifier's sampler and gates with a faster local energy.

Formula, results and failures: branch `research-index`, `library/formulas/iterated-backflow-with-three-electron-features.md` and the log of N-09.
