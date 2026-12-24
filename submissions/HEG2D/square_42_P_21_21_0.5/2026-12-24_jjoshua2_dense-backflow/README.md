# Slater-Jastrow-backflow state for the dense gas on HEG2D/square_42_P_21_21_0.5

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

**0.590124 ± 0.000059**, the weighted mean of 4 runs with the verifier's protocol (v1.14.3): 128 chains, 42 all-electron moves per sample, error bar from the verifier.

| Seed | Samples | Energy | Verifier status |
|---|---:|---:|---|
| 391049005 | 65,536 | 0.590036 ± 0.000114 | fail: kinetic_paths |
| 1249970213 | 65,536 | 0.590204 ± 0.000132 | warn: tails |
| 787311663 | 65,536 | 0.590022 ± 0.000117 | warn: tails |
| 68910641 | 65,536 | 0.590254 ± 0.000115 | pass |

**Warnings.** Seed 1249970213: tails, Hill tail index 2.57 (sqrt-n 3.22, 0.1% 2.57). Seed 787311663: tails, Hill tail index 2.88 (sqrt-n 2.99, 0.1% 2.88).

**One of the 4 runs failed a check**, and it is counted in the energy above. In seed 391049005 the `kinetic_paths` gate found a mean gap of 1.0e-03 between the forward Laplacian and finite differences of psi (limit 5.6e-04). Every single sample was within its own tolerance. We compared the two on 512 samples of our own: the largest gaps all had two opposite spins closer than 0.03 bohr, and without the eight worst samples the mean gap was about 1e-6. The finite-difference step is fixed at 0.0001 bohr, which is not small next to such a pair, where psi has its cusp. We take this as a limit of that step, but **a new run may fail the same gate**.

**Not the unmodified verifier.** On our CPU we replaced two inner functions by C++ versions of the same state: log|psi| in the moves, and the kinetic energy (`fastverify.py`). All other parts are the verifier's own code, and its physics gates used the JAX state. The unmodified verifier was run on 18-electron cells of the same form. On one shared seed the two gave 40.13255 and 40.13249, each ± 0.0009.

`logpsi-check` passes: the JAX state agrees with the C++ kernels to 2e-13 in log|psi|, and with a separate numpy version in sign, on 32 configurations.

Our earlier entry for this instance, [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86), is a bare plane-wave determinant at 0.7096 ± 0.0017.

## AI involvement

Claude (Anthropic) wrote the code, and trained and measured the state. The account owner set the goals.
