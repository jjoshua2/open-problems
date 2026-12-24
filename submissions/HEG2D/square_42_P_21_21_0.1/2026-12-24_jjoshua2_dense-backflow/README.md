# Slater-Jastrow-backflow state for the dense gas on HEG2D/square_42_P_21_21_0.1

Prepared by an AI system (Claude), not checked by a person. Energies are hartree per electron.

## The state

Plane-wave determinants of both spins at backflow positions, times the exponential of:

- a pair term with the exact cusp, cut off at half the cell, for like and unlike spins;
- eight shells of charge waves and eight of spin waves;
- a three-electron term: products of neighbour vectors from Gaussians of six widths. Each vector is bounded, so a cluster of electrons can't gain unlimited weight.

The backflow has three parts: a short-range polynomial, eight shells of plane waves, and the same bounded vectors.

- **Parameters:** 154.
- **Training:** the linear method, with each step chosen on held-out chains, on 4 CPU cores. Samples come from Hamiltonian Monte Carlo with our own C++ kernels.
- **Provenance:** the kernels descend from our earlier size-transfer entries for this model. All coefficients were fitted here.

Method, tests across sizes and densities, and failures are in the [research notes](https://github.com/jjoshua2/open-problems/blob/955b1d7fbe04c30795128dcf6477fb9db6b83420/research/dense-2d-gas/README.md).

## Measurement

**42.16607 ± 0.00046**, the weighted mean of 2 runs with the verifier's protocol (v1.14.3): 128 chains, 42 all-electron moves per sample, error bar from the verifier.

| Seed | Samples | Energy | Verifier status |
|---|---:|---:|---|
| 104615904 | 65,536 | 42.16698 ± 0.00067 | pass |
| 388487136 | 65,536 | 42.16525 ± 0.00064 | pass |

**Not the unmodified verifier.** On our CPU we replaced two inner functions by C++ versions of the same state: log|psi| in the moves, and the kinetic energy (`fastverify.py`). All other parts are the verifier's own code, and its physics gates used the JAX state. The unmodified verifier was run on 18-electron cells of the same form. On one shared seed the two gave 40.13255 and 40.13249, each ± 0.0009.

`logpsi-check` passes: the JAX state agrees with the C++ kernels to 1e-13 in log|psi|, and with a separate numpy version in sign, on 32 configurations.

Our earlier entry for this instance, [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86), is a bare plane-wave determinant at 42.3017 ± 0.0086.

## AI involvement

Claude (Anthropic) wrote the code, and trained and measured the state. The account owner set the goals.
