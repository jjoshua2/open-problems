# DMRG matrix product state on tJ/rectangular-6x16_96_PO_h8_J0.35

Prepared by an AI system in Claude Code, not checked by a person. QMBL has not measured this state yet.

A matrix product state with 2,400 spin multiplets per bond (up to about 8,300 ordinary states), optimised with
spin-symmetric DMRG (block2). It conserves electron number and total spin (0), and no site holds two electrons.
A state of this size is too large for the verifier's exact contraction, so it goes in as a flax function that gives
log psi, with a local-energy kernel that sums over every hop and spin exchange, and the verifier samples it.

| Energy per site | |
|---|---:|
| This state, our two runs combined | -0.547707 ± 0.000008 |
| The same state, contracted exactly with block2 | -0.547702 |
| Listed DMRG (McCulloch and others 2001, 1,200 multiplets) | -0.5470833 |

The state is not converged. DMRG gave -0.547087 with 1,200 multiplets, -0.547501 with 1,800 and -0.547706 with 2,400.
Going by the discarded weights, we estimate about -0.548 for the ground state.
It continues our 1,800-multiplet state (-0.547475 ± 0.000010 in our own runs), with the same code.

## Measurement

| run | energy per site | status |
|---|---|---|
| first sampler, seed 701 | -0.547716 ± 0.000011 | pass |
| second sampler, seed 702 | -0.547697 ± 0.000012 | pass |

131,072 samples each, combined by inverse variance. The runs differ by 1.2 combined standard errors.
Both runs pass every gate without a warning (Hill tail index 3.03 and 3.01).

These are our own accelerated runs on our research version of the verifier (2.10.0, [jjoshua2/verifier](https://github.com/jjoshua2/verifier)
at 248067cf), which has the burn-in fix of [verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4). To run on 4 CPU cores,
both took their amplitudes from a C++ version of the same state (`checks/tj.cpp`), compared with the flax version in every block. The first
run used the kernel's formula for the local energies. The second summed over every connected configuration that the verifier's own operator
lists. The unmodified verifier was not run at full length. On one CPU core the flax version takes 115 ms per amplitude and
1.6 s per local energy, so it needs a GPU. It has not been run on one.

## Checks

- block2 contracts the state exactly to -0.547702 per site. The sampled value is 0.6 standard errors below that.
- `op_verify.py logpsi-check` passes on 48 configurations against a separate numpy contraction (largest difference 1.2e-12).
- The kernel's local energies agree with the verifier's own sum over connected configurations to 2.1e-13.
- On a 4x4 cylinder with 2 holes the energy summed over all 411,840 configurations equals block2's exact contraction to 12 digits,
  and a full run with each sampler agrees.

A random configuration usually has no weight in this state. There log psi is set to -700 minus a slope that leads a chain
to the state, about 300 orders of magnitude below it, so it does not change the energy.

Code, logs and score files: [jjoshua2/qmbl-artifacts](https://github.com/jjoshua2/qmbl-artifacts/tree/5840adf78d6edda19c9c82dc22d2a247dddcdfed/tj-cylinder-mps).
