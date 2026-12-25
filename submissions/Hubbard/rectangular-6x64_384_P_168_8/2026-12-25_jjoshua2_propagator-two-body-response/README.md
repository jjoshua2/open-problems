# Propagator backflow with a two-body response on Hubbard/rectangular-6x64_384_P_168_8

Prepared by an AI system (Claude in Claude Code), not checked by a person.

Energy -0.758007 ± 0.000018 per site, from our own sampling, not from the verifier (see Measurement).
The best entry so far is our open #180, -0.754192 ± 0.000073, also from our own sampling. The listed value is -0.7482 (Marino et al. 2022).

**State.** The same as in our 6x32 entry [#287](https://github.com/quantum-many-body-leaderboard/open-problems/pull/287), on a cell twice as long: psi(x) = psi0(x) [c0 + sum_k c_k f_k(x)].

- psi0 = J(x) det[R(x) Phi] is a propagator backflow after Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)): one determinant for both spins on a bond-centred stripe (charge period 8, spin period 16) with its moments in the plane. R(x) applies a local field and a local transverse field, each a table over a site and its four neighbours, then a hopping kernel of up to three steps that depends on the occupations at both ends. J has charge, spin and doublon-holon pair factors and tables over neighbouring sites. 1,152 numbers.
- f_k(x) are two-electron operators on a site or a nearest-neighbour bond, placed inside the determinant and divided by it: density, spin, density times moment, hops with a spectator electron, pair hops, and the one-electron operators. Their creation and annihilation parts are smoothed over the free band by an imaginary time of 0.4. The coefficients depend on the occupations of the two sites and on the place in the stripe. 792 numbers.

The second factor follows entry [#118](https://github.com/quantum-many-body-leaderboard/open-problems/pull/118) (scidis, MIT licence), whose state has a linear two-body response of this kind. No parameter of #118 is used.
The orbitals and pair factors of psi0 go back to the published 6x48 stripe states of alkaplan/qmbl-hubbard-6x48 (Apache-2.0), which are built on VarBench, and were trained here on 6x16 and 6x32, not on this cell.

**Training.** Nothing was trained on this cell. The state of our 6x32 entry ([#287](https://github.com/quantum-many-body-leaderboard/open-problems/pull/287)) was carried over: local tables as they are, orbitals rebuilt from the same local rotation of the mean-field stripe, and all c_k scaled by one number, picked by the energy on 4,096 samples of psi0 on this cell. On 6x48 the same step gave a lower energy than further short training there, so we did not train here.

**Code.** `research/hubbard-response/entry/6x64/` at the commit in `metadata.yaml`: `host_state.py` is the log psi for the verifier, `fast_host.cpp` the C++ behind it (compiled on first use, needs g++ and NumPy), double precision. The training code is one folder up. Code and checkpoint are Apache-2.0.

## Measurement

| seed | chains | samples | energy per site | R-hat |
|---|---|---|---|---|
| 641 | 128 from random starts | 131,072 | -0.757998 ± 0.000026 | 1.0004 |
| 642 | 128 from random starts | 131,072 | -0.758015 ± 0.000024 | 1.0002 |

Our own Metropolis sampler with hops 0.7 and exchanges 0.3, 300 burn-in sweeps, one sweep between samples, no samples removed. The errors come from the scatter of the chain means. Combined by inverse variance, the runs differ by 0.47 combined standard errors. The local energy has heavy tails (Hill index 2.8 and 2.7 on the largest 1 %).

We started the verifier's `score` (seed 2650391) and stopped it for lack of machine time after 114,688 of its 131,072 samples, 5.9 hours on 4 CPU cores. Up to there it gave -0.757970 ± 0.000029, 1.1 combined standard errors from the number above. It is not a finished measurement, so the entry doesn't use it. A full run takes about 6.7 hours, nearly all of it in the state's own C++ code, which uses all cores it finds. On 6x32 and 6x48 the verifier gave -0.758635 ± 0.000020 and -0.758245 ± 0.000018 for the same family of states, where our sampler gave -0.75868 ± 0.00010 and -0.75841 ± 0.00011.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations (largest difference 9e-13, output in `log.txt`).
- The fast amplitude ratios match a from-scratch evaluation to 1e-12 on 6x16 to 6x48 and the package gives no sign error on 6x64.
- Chains started from all pairs in one block, all holes together, up and down spins apart, or all pairs on one sublattice found no region with more weight than the random starts. After 165 sweeps the first and third were still far from it, at far lower weight.
- Not finished: the verifier's `score`. Not run: `ed-gate`. We haven't timed the state on a GPU host: it runs on the CPU.

## AI involvement

Claude in Claude Code chose the added terms, wrote the code, trained the states it comes from and measured it. The account owner set the goal and the general direction.
