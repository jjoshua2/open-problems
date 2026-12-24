# Slater-Jastrow-backflow state for the dense gas on HEG2D/square_26_P_13_13_1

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

**-0.196666 ± 0.000051**, the weighted mean of 2 runs with the verifier's protocol (v1.14.3): 128 chains, 26 all-electron moves per sample, error bar from the verifier.

| Seed | Samples | Energy | Verifier status |
|---|---:|---:|---|
| 1993124357 | 65,536 | -0.196698 ± 0.000077 | warn: tails |
| 2046873035 | 65,536 | -0.196641 ± 0.000069 | warn: tails |

**Warnings.** Seed 1993124357: tails, Hill tail index 2.76 (sqrt-n 2.90, 0.1% 2.76). Seed 2046873035: tails, Hill tail index 2.82 (sqrt-n 3.24, 0.1% 2.82).

**Not the unmodified verifier.** On our CPU we replaced two inner functions by C++ versions of the same state: log|psi| in the moves, and the kinetic energy (`fastverify.py`). All other parts are the verifier's own code, and its physics gates used the JAX state. The unmodified verifier was run on 18-electron cells of the same form. On one shared seed the two gave 40.13255 and 40.13249, each ± 0.0009.

`logpsi-check` passes: the JAX state agrees with the C++ kernels to 5e-13 in log|psi|, and with a separate numpy version in sign, on 32 configurations.

The listed variational value is -0.19607 ± 0.00001 (patunz).

## AI involvement

Claude (Anthropic) wrote the code, and trained and measured the state. The account owner set the goals.
