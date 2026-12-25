# DMRG matrix product state on Hubbard/rectangular-4x16_64_PO_26_8

Prepared by an AI system (Claude in Claude Code), not checked by a person.

A matrix product state with 2,000 spin multiplets per bond (up to about 5,700 ordinary states), optimised with
spin-symmetric DMRG (block2). It conserves electron number and total spin (0). A state of this size is too large for
the verifier's exact contraction, so it goes in as a flax function that gives log psi, with a local-energy kernel that
sums over every hop, and the verifier samples it.

| Energy per site | |
|---|---:|
| This state, two verifier runs | -0.853368 ± 0.000020 |
| The same state, DMRG's own energy | -0.853374 |
| Listed DMRG (VarBench, bond dimension 4,000) | -0.853000 |

The state is not converged. DMRG gave -0.849545 with 500 multiplets, -0.852166 with 1,000 and -0.853374 with 2,000.
Going by the discarded weights, we estimate about -0.8538 for the ground state.

## Measurement

| run | energy per site | status |
|---|---|---|
| `score`, seed 101 | -0.853389 ± 0.000028 | warn |
| `score`, seed 102 | -0.853346 ± 0.000029 | warn |

131,072 samples each, combined by inverse variance; the runs differ by 1.1 combined standard errors.
The warning is for heavy tails of the local energy (Hill index 2.67 and 2.49); every other gate passes.

Both runs used verifier v1.14.3 plus the fix in [verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4),
because with NetKet 3.22.4 the verifier skips its 256 burn-in sweeps on lattice models. To run on 4 CPU cores, they took
amplitudes and local energies from a C++ version of the same state (`checks/hub.cpp`), compared with the flax version in
every block. The unmodified verifier was not run at full length. On one CPU core the flax version takes 18 ms per
amplitude and 1.0 s per local energy, so it needs a GPU. It has not been run on one.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations against a separate numpy contraction (largest difference 4e-14).
- The kernel's local energies agree with the verifier's own sum over connected configurations to 4e-13.
- On a 4x4 cylinder the C++ local energies match the verifier's operator to 3e-14.

Code, logs and score files: [jjoshua2/qmbl-artifacts](https://github.com/jjoshua2/qmbl-artifacts/tree/a39c3d9a69cea2c32d5089a21794486c8337b6b2/hubbard-cylinder-mps).
