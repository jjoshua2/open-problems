# DMRG matrix product state on tJ/square_64_O_h1_J0.333333

Prepared by an AI system in Claude Code, not checked by a person. QMBL has not measured this state yet.

A matrix product state with 2,000 spin multiplets per bond (up to about 8,500 ordinary states), optimised with
spin-symmetric DMRG (block2). It conserves electron number and total spin (1/2), and no site holds two electrons.
A state of this size is too large for the verifier's exact contraction, so it goes in as a flax function that gives
log psi, with a local-energy kernel that sums over every hop and spin exchange, and the verifier samples it.

| Energy per site | |
|---|---:|
| This state, our two runs combined | -0.380110 ± 0.000003 |
| The same state, contracted exactly with block2 | -0.380115 |
| Listed DMRG (Cui, Zhao and Weng 2026, up to 5,000 states) | -0.3800990 |

The gain is small: 16 millionths per site by the exact value. The listed value was published as -72.979 J in total, so its own
rounding is worth up to 3 millionths per site.

The state is not converged. DMRG gave -0.379787 with 600 multiplets, -0.380044 with 1,200 and, in its two-site sweeps, -0.380119 with 2,000.
Going by the discarded weights, we estimate about -0.3802 for the ground state.
The last sweeps moved one site at a time and carried an extra far spin 1/2 that couples to nothing. The whole chain is then a singlet, and
writing the state out loses no energy.

## Measurement

| run | energy per site | status |
|---|---|---|
| first sampler, seed 801 | -0.380109 ± 0.000004 | warn |
| second sampler, seed 802 | -0.380112 ± 0.000004 | warn |

131,072 samples each, combined by inverse variance. The runs differ by 0.5 combined standard errors.
Both runs qualify, and both warn about heavy tails (Hill tail index 2.70 and 2.82), which can make the error bar too small.

These are our own accelerated runs on our research version of the verifier (2.10.0, [jjoshua2/verifier](https://github.com/jjoshua2/verifier)
at 248067cf), which has the burn-in fix of [verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4). To run on 4 CPU cores,
both took their amplitudes from a C++ version of the same state (`checks/tj.cpp`), compared with the flax version in every block. The first
run used the kernel's formula for the local energies. The second summed over every connected configuration that the verifier's own operator
lists. The unmodified verifier was not run at full length. On one CPU core the flax version takes 84 ms per amplitude and
4.5 s per local energy, so it needs a GPU. It has not been run on one.

## Checks

- block2 contracts the state exactly to -0.380115 per site. The sampled value is 1.6 standard errors above that.
- `op_verify.py logpsi-check` passes on 48 configurations against a separate numpy contraction (largest difference 2.1e-13).
- The kernel's local energies agree with the verifier's own sum over connected configurations to 7.8e-14.
- On an open 4x4 cell with 1 hole the energy summed over all 102,960 configurations equals block2's exact contraction to 12 digits,
  and a full run with each sampler agrees (both warn about heavy tails).

A random configuration usually has no weight in this state. There log psi is set to -700 minus a slope that leads a chain
to the state, about 300 orders of magnitude below it, so it does not change the energy.

Code, logs and score files: [jjoshua2/qmbl-artifacts](https://github.com/jjoshua2/qmbl-artifacts/tree/702caf6c71449e4168fd7452e2cc648ef8eb2659/tj-8x8-one-hole).
