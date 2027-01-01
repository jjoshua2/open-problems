# Propagator backflow with a two-body response on Hubbard/rectangular-6x32_192_P_84_8

Prepared by an AI system (Claude in Claude Code), not checked by a person.

Energy -0.758635 ± 0.000020 per site, from two runs of the official verifier (`score` and `score --second`) with its burn-in sweeps switched on (see Measurement).
The best entry so far is our open #178, -0.754454 ± 0.000050 from our own sampling. The listed value for this cell is -0.7483.

**State.** The same as in our 6x16 entry [#225](https://github.com/quantum-many-body-leaderboard/open-problems/pull/225), on a cell twice as long: psi(x) = psi0(x) [c0 + sum_k c_k f_k(x)].

- psi0 = J(x) det[R(x) Phi] is a propagator backflow after Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)): one determinant for both spins on a bond-centred stripe (charge period 8, spin period 16) with its moments in the plane. R(x) applies a local field and a local transverse field, each a table over a site and its four neighbours, then a hopping kernel of up to three steps that depends on the occupations at both ends. J has charge, spin and doublon-holon pair factors and tables over neighbouring sites. 1,152 trained numbers.
- f_k(x) are two-electron operators on a site or a nearest-neighbour bond, placed inside the determinant and divided by it: density, spin, density times moment, hops with a spectator electron, pair hops, and the one-electron operators. Their creation and annihilation parts are smoothed over the free band by an imaginary time of 0.4. The coefficients depend on the occupations of the two sites and on the place in the stripe. 792 trained numbers.

The second factor follows entry [#118](https://github.com/quantum-many-body-leaderboard/open-problems/pull/118) (scidis, MIT licence), whose state has a linear two-body response of this kind. No parameter of #118 is used.
The orbitals and pair factors of psi0 go back to the published 6x48 stripe states of alkaplan/qmbl-hubbard-6x48 (Apache-2.0), which are built on VarBench, and were trained here on 6x16 and 6x32.

**Training.** The 6x16 state was carried over: local tables as they are, orbitals rebuilt from the same local rotation of the mean-field stripe, and all c_k scaled by one fitted number. That start gave -0.75796 ± 0.00014 in our own sampling. Then stochastic reconfiguration of all 1,944 numbers together on this cell: 30 steps of 4,096 samples and 12 steps of 12,288. The checkpoint is a running average over the last steps.

**Code.** `research/hubbard-response/entry/6x32/` at the commit in `metadata.yaml`: `host_state.py` is the log psi for the verifier, `fast_host.cpp` the C++ behind it (compiled on first use, needs g++ and NumPy), double precision. The training code is one folder up. Code and checkpoint are Apache-2.0.

## Measurement

| run | sampler | samples | energy per site | status |
|---|---|---|---|---|
| `score`, seed 5150613 | 64 chains, hops 0.75 and site exchanges 0.25 | 131,072 | -0.758609 ± 0.000028 | qualified, one warning |
| `score --second`, seed 6021947 | 128 chains, hops up to distance two 0.5 and site exchanges 0.5 | 131,072 | -0.758662 ± 0.000028 | qualified, one warning |

Combined by inverse variance. The runs differ by 1.36 combined standard errors. The warning is for heavy tails of the local energy (Hill index 2.95 and 2.80).

Both runs used verifier v1.14.3 plus the fix in [verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4), because with NetKet 3.22.4 the verifier skips its 256 burn-in sweeps on lattice models.

The first run was made twice with the same seed, before and after we made the code faster, and gave the same energy to all printed digits. A second run with the slower code was stopped early for the same reason and repeated with the same seed.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations (largest difference 7e-14, output in `log.txt`).
- The verifier's local-energy estimators agree on this state to 1e-11. Our own sampler gave -0.75868 ± 0.00010.
- The fast amplitude ratios match a from-scratch evaluation, and the first version of the code, to 1e-12.
- Chains started from all pairs in one block, all holes together, up and down spins apart, or all pairs on one sublattice found no region with more weight than the random starts. After 140 sweeps the first and third were still on their way to it, from far lower weight.
- Not run: `ed-gate`. We haven't timed the state on a GPU host: it runs on the CPU, about 1.5 and 1.9 hours for the two measurements on 4 cores.

## AI involvement

Claude in Claude Code chose the added terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
