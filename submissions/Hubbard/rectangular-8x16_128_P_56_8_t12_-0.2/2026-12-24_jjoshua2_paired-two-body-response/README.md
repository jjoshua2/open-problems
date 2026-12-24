# Paired propagator backflow with a two-body response on Hubbard/rectangular-8x16_128_P_56_8_t12_-0.2

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.

Energy -0.743581 ± 0.000087 per site, from a run of the official verifier with its burn-in sweeps switched on (see Measurement). **The sample budget was reduced to 32,768**, because we only have a 4-core CPU.
The listed value for this cell is -0.7419, so this is 0.0017 per site lower.

**State.** psi(x) = psi0(x) [c0 + sum_k c_k f_k(x)].

- psi0 = J(x) Pf[R(x) F R(x)^T] is a propagator backflow after Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)) with a pair function F in place of the orbitals. F starts from a mean field with bond-centred stripes 4 rows apart (spin period 8, two stripes that run along the long side, about half a hole per unit length of stripe), moments in the plane, and a weak d-wave pair field. R(x) applies a local field and a local transverse field, each a table over a site and its four neighbours, then a hopping kernel of up to three steps that depends on the occupations at both ends. J has charge, spin and doublon-holon pair factors and tables over neighbouring sites.
- f_k(x) are two-electron operators on a site or a nearest-neighbour bond, placed inside the Pfaffian and divided by it: density, spin, density times moment, hops with a spectator electron, pair hops, and the one-electron operators. Their creation and annihilation parts are smoothed over the free band by an imaginary time of 0.4. The coefficients depend on the occupations of the two sites. The Wick contractions include the anomalous ones that pairs bring.

This order is the one Chen et al. ([arXiv:2610.30321](https://arxiv.org/abs/2610.30321)) find lowest at t' = -0.2. Stripes farther apart gain nothing from pairs in our states. The second factor follows entry #118 (scidis, MIT licence), whose state has a linear two-body response of this kind; no parameter of #118 is used.
The tables come from our own 16x8 states at t' = -0.3 and before that from 6x16 at t' = 0, whose orbitals and pair factors started from the published 6x48 stripe states of alkaplan/qmbl-hubbard-6x48 (Apache-2.0), which are built on VarBench.

**Training.** 30 steps of stochastic reconfiguration on psi0 (4,096 samples each, 1,525 parameters), then the c_k by a linear fit on 5,120 samples of psi0 and a second linear fit (326 free numbers) on 6,400 samples of the whole state.
The response gains 0.0026(2), the second fit 0.0005(1), per site on held-out chains.

**Code.** `research/hubbard-paired-response/8x16_t12_-0.2/` at the commit in `metadata.yaml`: `host_state.py` is the log psi for the verifier, `host.cpp` the C++ behind it (compiled on first use, needs g++ and NumPy), double precision. The README one folder up says how the state was made. Code and checkpoint are Apache-2.0.

## Measurement

| run | samples | energy per site | result |
|---|---|---|---|
| `score`, seed 1 | 32,768 | -0.743581 ± 0.000087 | qualified, status warn |

Seed 1: tails: Hill tail index 2.96 (sqrt-n 2.96, 0.1% nan).

The run used verifier v1.14.3 with one line changed as in [verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4), because with NetKet 3.22.4 the verifier skips its 256 burn-in sweeps on lattice models. Use a `--chunk-size` in the tens of thousands (we used 32768 with `--host-chunk 65536`): this state is slow when asked in small batches.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations against the from-scratch evaluation (largest difference 2e-10, output in `log.txt`).
- The verifier's two local-energy estimators agree on this state (largest difference 2e-10).
- Not run: `score --second`, the full-budget `score`, `ed-gate`. We haven't timed the state on a GPU host: it runs on the CPU, 2.2 hours for 32,768 samples on 4 cores.

## AI involvement

Claude Opus 5.6 and other Claude sessions in Claude Code chose the added terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
