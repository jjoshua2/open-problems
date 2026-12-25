# DMRG matrix product state on Hubbard/rectangular-4x16_64_PO_32_2

Prepared by an AI system (Claude in Claude Code), not checked by a person.

A matrix product state with 2,500 spin multiplets per bond (up to about 7,000 ordinary states), optimised with
spin-symmetric DMRG (block2). It conserves electron number and total spin (0). A state of this size is too large for
the verifier's exact contraction, so it goes in as a flax function that gives log psi, with a local-energy kernel that
sums over every hop, and the verifier samples it.

| Energy per site | |
|---|---:|
| This state, two verifier runs | -1.171280 ± 0.000008 |
| The same state, DMRG's own energy | -1.171283 |
| Listed DMRG (VarBench) | -1.1710781 |

The state is not converged. DMRG gave -1.169934 with 500 multiplets, -1.171194 with 2,000 and -1.171283 with 2,500.
Going by the discarded weights, we estimate about -1.1714 for the ground state.

## Measurement

| run | energy per site | status |
|---|---|---|
| `score`, seed 401 | -1.171287 ± 0.000011 | warn |
| `score`, seed 402 | -1.171272 ± 0.000011 | warn |

131,072 samples each, combined by inverse variance; the runs differ by 1.0 combined standard errors.
Both runs carry a warning for heavy tails of the local energy (Hill index 2.54 and 2.55). Every other gate passes.

Both runs used verifier v1.14.3 plus the fix in [verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4),
because with NetKet 3.22.4 the verifier skips its 256 burn-in sweeps on lattice models. To run on 4 CPU cores, they took
amplitudes and local energies from a C++ version of the same state (`checks/hub.cpp`), compared with the flax version in
every block. The unmodified verifier was not run at full length. On one CPU core the flax version takes 20 ms per
amplitude and 0.9 s per local energy, so it needs a GPU. It has not been run on one.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations against a separate numpy contraction (largest difference 1.4e-13).
- The kernel's local energies agree with the verifier's own sum over connected configurations to 6e-13.
- On a 4x4 cylinder the C++ local energies match the verifier's operator to 3e-14.

Code, logs and score files: [jjoshua2/qmbl-artifacts](https://github.com/jjoshua2/qmbl-artifacts/tree/04eff7916e19813a1daec29931488f7ce1885de7/hubbard-cylinder-mps).
