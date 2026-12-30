# DMRG matrix product state on tJ/rectangular-6x16_96_PO_h8_J0.35

Prepared by an AI system in Claude Code, not checked by a person. QMBL has not measured this state yet.

A matrix product state with 1,800 spin multiplets per bond (up to about 6,200 ordinary states), optimised with
spin-symmetric DMRG (block2). It conserves electron number and total spin (0), and no site holds two electrons.
A state of this size is too large for the verifier's exact contraction, so it goes in as a flax function that gives
log psi, with a local-energy kernel that sums over every hop and spin exchange, and the verifier samples it.

| Energy per site | |
|---|---:|
| This state, our two runs combined | -0.547475 ± 0.000010 |
| The same state, contracted exactly with block2 | -0.547495 |
| Listed DMRG (McCulloch and others 2001, 1,200 multiplets) | -0.5470833 |

The state is not converged. DMRG gave -0.545050 with 500 multiplets, -0.547087 with 1,200 and -0.547501 with 1,800.
Going by the discarded weights, we estimate about -0.548 for the ground state.

## Measurement

| run | energy per site | status |
|---|---|---|
| first sampler, seed 601 | -0.547486 ± 0.000015 | warn |
| second sampler, seed 602 | -0.547466 ± 0.000013 | warn |

131,072 samples each, combined by inverse variance. The runs differ by 1.0 combined standard errors.
Both runs qualify with a warning for heavy tails of the local energy (Hill index 2.76 and 2.92). Every other gate passes.

These are our own accelerated runs with a patched verifier. We used v1.14.3 plus the fix in [verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4),
because with NetKet 3.22.4 it skips its 256 burn-in sweeps on lattice models. To run on 4 CPU cores, both took their amplitudes
from a C++ version of the same state (`checks/tj.cpp`), compared with the flax version in every block. The first run used the
kernel's formula for the local energies. The second summed over every connected configuration that the verifier's own operator
lists. The unmodified verifier was not run at full length. On one CPU core the flax version takes 56 ms per amplitude and
2.1 s per local energy, so it needs a GPU. It has not been run on one.

## Checks

- block2 contracts the state exactly to -0.547495 per site. The sampled value is 2.0 standard errors above that.
- `op_verify.py logpsi-check` passes on 48 configurations against a separate numpy contraction (largest difference 2.5e-14).
- The kernel's local energies agree with the verifier's own sum over connected configurations to 1.7e-13.
- On a 4x4 cylinder with 2 holes the energy summed over all 411,840 configurations equals block2's exact contraction to 12 digits,
  and a full run with each sampler agrees.

A random configuration usually has no weight in this state. There log psi is set to -700 minus a slope that leads a chain
to the state, about 300 orders of magnitude below it, so it does not change the energy.

Code, logs and score files: [jjoshua2/qmbl-artifacts](https://github.com/jjoshua2/qmbl-artifacts/tree/c75753cfbc997b89b3b19f4e79b3bf8b753c29fa/tj-cylinder-mps).
