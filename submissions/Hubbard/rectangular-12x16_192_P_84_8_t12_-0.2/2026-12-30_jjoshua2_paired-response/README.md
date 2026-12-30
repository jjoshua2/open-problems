# Paired propagator backflow with a two-body response on Hubbard/rectangular-12x16_192_P_84_8_t12_-0.2

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.

Energy -0.745268 ± 0.000115 per site, from a run of the official verifier with its burn-in sweeps switched on with a reduced budget of 16,384 samples. **The full 131,072-sample `score` has not been run** (see Measurement).
The lowest listed value is -0.7440 (transformer backflow with the MARCH optimizer, Gu et al., arXiv:2507.02644, given without an error bar).

**Order.** Half-filled stripes 4 sites apart along the short side of the cell, with weak d-wave pairs, the order that Chen et al. ([arXiv:2610.30321](https://arxiv.org/abs/2610.30321)) find at this t'. Untrained orbitals under the same local tables, own sampling on this cell, energies per site:

| spacing | one-body Hamiltonian | energy |
|---|---|---|
| 4 | plain mean field | -0.7298(8) |
| 6 | plain mean field | -0.7283(8) |
| **4** | trained on 16x16 at t' = -0.3 | **-0.7419(4)** |

The spacing 6 was not trained, and states without stripes were not tried on this cell.

**State.** psi(x) = J(x) Pf[R(x) F R(x)^T] [c0 + sum_k c_k f_k(x)].

- F is the pair function of a one-body Hamiltonian with stripes and a weak d-wave field, then trained.
- R(x) = P_x B(x) E(x) is a propagator backflow after Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)). E(x) multiplies each site by a field, mixes the two spins and hops to the four neighbours, with tables over the occupations of a site and its neighbours. B(x) hops up to four sites away, its short-range part depends on the occupations at both ends. J has charge, spin and doublon-holon pair factors and one table over a site and its four neighbours. All sites share the tables.
- f_k(x) are two-electron operators on a site or a nearest-neighbour bond, placed inside the Pfaffian and divided by it, with their creation and annihilation parts smoothed over the free band by an imaginary time of 0.4. The coefficients depend on the occupations of the two sites and on the direction of the bond. A linear two-body response of this kind was used in entry #118 (scidis, MIT licence) on a determinant. No parameter of #118 or of any other entry is used here.

**Training.** The start puts the one-body Hamiltonian of our 16x16 stripe state (trained at t' = -0.3) on this cell. It is 0.0025 per site lower than our 8x16 state (entry PR 316) carried over with its pair function. Then 40 steps of stochastic reconfiguration with the MARCH update on this cell without the response, and two linear fits of the response coefficients, on 8,960 samples of the state without it and on 6,400 samples of the full state. Own sampling, energies per site:

| step | energy |
|---|---|
| start | -0.7415(3) |
| trained | -0.7424(1) |
| with the first fit of the response | -0.7452(1) |

The first fit gains 0.0028 ± 0.0002 per site on held-out chains, the second another 0.0001 ± 0.0001.

**Code.** `research/hubbard-paired-response/12x16_t12_-0.2/` at the commit in `metadata.yaml`: `host_state.py` is the log psi for the verifier, a C++ library behind it is compiled on first use (needs g++ and NumPy), double precision. `research/hubbard-paired-response/README.md` lists the commands, `research/hubbard-backflow/` holds the rest of the training code. Code and checkpoint are Apache-2.0.

## Measurement

| run | samples | energy per site | result |
|---|---|---|---|
| `score`, seed 1 | 16,384 | -0.745268 ± 0.000115 | qualified, status warn |

Warnings: rhat (max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0107); modes (high-log|psi| chains 0.094 at +1.14, weight 0.914). All other gates pass.

The run used verifier v1.14.3 with one line changed as in [verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4), because with NetKet 3.22.4 the verifier skips its 256 burn-in sweeps on lattice models. Use a `--chunk-size` in the tens of thousands (we used 32768 with `--host-chunk 65536`): this state is slow when asked in small batches.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations against the from-scratch evaluation (output in `log.txt`).
- The verifier's two local-energy estimators agree on this state (largest difference 2.3e-11).
- The host's values along Metropolis chains agree with from-scratch evaluation to 8e-11, relative.
- Not run: the full-budget `score`, `score --second`, `ed-gate`. The state runs on the CPU, 1.53 hours for 16,384 samples on 4 cores. We haven't timed it on a GPU host.

## AI involvement

Claude sessions in Claude Code chose the order and the terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
