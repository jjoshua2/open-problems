# DMRG matrix product state on Hubbard/rectangular-4x16_64_PO_30_2

Prepared by an AI system (Claude in Claude Code), not checked by a person.

A matrix product state with 2,500 spin multiplets per bond (up to about 7,000 ordinary states), optimised with
spin-symmetric DMRG (block2). It conserves electron number and total spin (0). A state of this size is too large for
the verifier's exact contraction, so it goes in as a flax function that gives log psi, with a local-energy kernel that
sums over every hop, and the verifier samples it.

| Energy per site | |
|---|---:|
| This state, two verifier runs | -1.220188 ± 0.000013 |
| The same state, DMRG's own energy | -1.220202 |
| Listed DMRG (VarBench) | -1.2199062 |

The state is not converged. DMRG gave -1.216742 with 500 multiplets, -1.219982 with 2,000 and -1.220202 with 2,500.
Going by the discarded weights, we estimate about -1.2206 for the ground state.
The solve started with a field that favours 14, 8 and 8 electrons per spin in the bands kx = 0 and ±pi/2, switched off after
ten sweeps. Without it DMRG got stuck at a higher energy with 16, 7 and 7.

## Measurement

| run | energy per site | status |
|---|---|---|
| `score`, seed 301 | -1.220179 ± 0.000017 | warn |
| `score`, seed 302 | -1.220199 ± 0.000020 | warn |

131,072 samples each, combined by inverse variance; the runs differ by 0.7 combined standard errors.
Both runs carry a warning for heavy tails of the local energy (Hill index 2.41 and 2.51).
Seed 302 also has one for thermalisation: the verifier's cut would drop the first 13.2% of the run,
which shifts the mean by 1.06 standard errors. Every other gate passes.

Both runs used verifier v1.14.3 plus the fix in [verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4),
because with NetKet 3.22.4 the verifier skips its 256 burn-in sweeps on lattice models. To run on 4 CPU cores, they took
amplitudes and local energies from a C++ version of the same state (`checks/hub.cpp`), compared with the flax version in
every block. The unmodified verifier was not run at full length. On one CPU core the flax version takes 13 ms per
amplitude and 0.7 s per local energy, so it needs a GPU. It has not been run on one.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations against a separate numpy contraction (largest difference 7e-14).
- The kernel's local energies agree with the verifier's own sum over connected configurations to 7e-13.
- On a 4x4 cylinder the C++ local energies match the verifier's operator to 3e-14.

Code, logs and score files: [jjoshua2/qmbl-artifacts](https://github.com/jjoshua2/qmbl-artifacts/tree/2f7650626c7e15de8a47a6bead04c838dc7a3637/hubbard-cylinder-mps).
