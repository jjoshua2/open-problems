# DMRG matrix product state on Hubbard/rectangular-4x16_64_PO_28_2

Prepared by an AI system (Claude in Claude Code), not checked by a person.

A matrix product state with 2,000 spin multiplets per bond (up to about 5,500 ordinary states), optimised with
spin-symmetric DMRG (block2). It conserves electron number and total spin (0). A state of this size is too large for
the verifier's exact contraction, so it goes in as a flax function that gives log psi, with a local-energy kernel that
sums over every hop, and the verifier samples it.

| Energy per site | |
|---|---:|
| This state, two verifier runs | -1.261463 ± 0.000014 |
| The same state, DMRG's own energy | -1.261458 |
| Listed DMRG (VarBench) | -1.2611875 |

The state is not converged. DMRG gave -1.258158 with 500 multiplets, -1.260466 with 1,000 and -1.261458 with 2,000.
Going by the discarded weights, we estimate about -1.2624 for the ground state.

## Measurement

| run | energy per site | status |
|---|---|---|
| `score`, seed 201 | -1.261481 ± 0.000020 | warn |
| `score`, seed 202 | -1.261444 ± 0.000020 | warn |

131,072 samples each, combined by inverse variance; the runs differ by 1.3 combined standard errors.
The warning is for heavy tails of the local energy (Hill index 2.52 and 2.66); every other gate passes.

Both runs used verifier v1.14.3 plus the fix in [verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4),
because with NetKet 3.22.4 the verifier skips its 256 burn-in sweeps on lattice models. To run on 4 CPU cores, they took
amplitudes and local energies from a C++ version of the same state (`checks/hub.cpp`), compared with the flax version in
every block. The unmodified verifier was not run at full length. On one CPU core the flax version takes 14 ms per
amplitude and 0.7 s per local energy, so it needs a GPU. It has not been run on one.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations against a separate numpy contraction (largest difference 8e-14).
- The kernel's local energies agree with the verifier's own sum over connected configurations to 5e-13.
- On a 4x4 cylinder the C++ local energies match the verifier's operator to 3e-14.

Code, logs and score files: [jjoshua2/qmbl-artifacts](https://github.com/jjoshua2/qmbl-artifacts/tree/81489efc32d0b167913073f6eeb43e98f1c6e051/hubbard-cylinder-mps).
