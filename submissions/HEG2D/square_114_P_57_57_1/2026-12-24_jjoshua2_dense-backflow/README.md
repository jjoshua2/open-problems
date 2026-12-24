# Slater-Jastrow-backflow state for the dense gas on HEG2D/square_114_P_57_57_1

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

**-0.208610 ± 0.000022**, the weighted mean of 2 runs with the verifier's protocol (v1.14.3): 128 chains, 114 all-electron moves per sample, error bar from the verifier.

| Seed | Samples | Energy | Verifier status |
|---|---:|---:|---|
| 1491286957 | 65,536 | -0.208653 ± 0.000032 | pass |
| 1185023367 | 65,536 | -0.208570 ± 0.000031 | warn: modes |

**Warnings.** Seed 1185023367: modes, high-log|psi| chains 0.008 at +1.01, weight 0.0587.

**Close to a limit.** In the first run the mean gap of `kinetic_paths` was 4.0e-4, with a limit of 4.3e-4. In the second it was 3.1e-5. The finite-difference step of 0.0001 bohr is fixed, and at 42 electrons and rs 0.5 the largest gaps sat on opposite spins closer than 0.03 bohr. **A new run may fail this gate.**

**Memory.** The continuity gate evaluates 4,096 configurations at once, about 15 GB for this state. We ran that gate and `kinetic_paths` in smaller batches with the same arithmetic.

**Not the unmodified verifier.** On our CPU we replaced two inner functions by C++ versions of the same state: log|psi| in the moves, and the kinetic energy (`fastverify.py`). All other parts are the verifier's own code, and its physics gates used the JAX state. The unmodified verifier was run on 18-electron cells of the same form. On one shared seed the two gave 40.13255 and 40.13249, each ± 0.0009.

`logpsi-check` passes: the JAX state agrees with the C++ kernels to 3e-11 in log|psi|, and with a separate numpy version in sign, on 32 configurations.

The published variational value for this cell is -0.19835 ± 0.0002.

## AI involvement

Claude (Anthropic) wrote the code, and trained and measured the state. The account owner set the goals.
