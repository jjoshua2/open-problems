# Paired propagator backflow with a two-body response, averaged over stripe positions on Hubbard/rectangular-8x12_96_P_42_8_t12_-0.2

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.

Energy -0.747142 ± 0.000180 per site, from a run of the official verifier with its burn-in sweeps switched on with a reduced budget of 8,192 samples. **The full 131,072-sample `score` has not been run** (see Measurement).
The lowest listed value is -0.7456 (transformer backflow with the MARCH optimizer, Gu et al., arXiv:2507.02644, given without an error bar).

**Order.** Half-filled stripes 4 sites apart along the long side of the cell, with d-wave pairs, the order that Chen et al. ([arXiv:2610.30321](https://arxiv.org/abs/2610.30321)) find at this t'. Untrained orbitals under the same local tables, own sampling on this cell, best of two or three pairing fields, energies per site:

| stripes 4 apart | uniform antiferromagnet | no moments |
|---|---|---|
| **-0.7422(8)** | -0.7338(10) | -0.7227(20) |

Stripes 5 or 6 apart were not tried on this cell.

**State.** psi(x) = sum_d s_d(x) phi(T_d x), phi(x) = J(x) Pf[R(x) F R(x)^T] [c0 + sum_k c_k f_k(x)].

- The sum runs over the four shifts T_d of the stripes by d = 0, 1, 2, 3 sites. phi is already symmetric under all other translations. s_d is the sign of putting the moved electrons back in order. We took the averaging of a finished state from Viteritti et al. ([arXiv:2604.21978](https://arxiv.org/abs/2604.21978)). The overlap of the state with its copy one site over is 0.24.
- F is the pair function of a one-body Hamiltonian with stripes and a d-wave field, then trained.
- R(x) = P_x B(x) E(x) is a propagator backflow after Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)). E(x) multiplies each site by a field, mixes the two spins and hops to the four neighbours, with tables over the occupations of a site and its neighbours. B(x) hops up to four sites away, its short-range part depends on the occupations at both ends. J has charge, spin and doublon-holon pair factors and one table over a site and its four neighbours. All sites share the tables.
- f_k(x) are two-electron operators on a site or a nearest-neighbour bond, placed inside the Pfaffian and divided by it, with their creation and annihilation parts smoothed over the free band by an imaginary time of 0.4. The coefficients depend on the occupations of the two sites and on the direction of the bond. A linear two-body response of this kind was used in entry #118 (scidis, MIT licence) on a determinant. No parameter of #118 or of any other entry is used here.

**Training.** 50 steps of stochastic reconfiguration with the MARCH update on this cell without the response and the average, from tables trained on 8x16 at the same t'. Then two linear fits of the coefficients in the averaged state, on 5,120 samples of phi without the response and on 6,144 samples of the full phi. Own sampling, energies per site:

| step | energy |
|---|---|
| paired backflow, trained | -0.7431(2) |
| the same, averaged over the four shifts | -0.7440(3) |
| with the first fit of the response, not averaged | -0.7457(2) |
| with the first fit of the response, averaged | -0.7467(2) |

The first fit gains 0.0024 ± 0.0002 per site on held-out chains, the second another 0.0003 ± 0.0001.

**Code.** `research/hubbard-averaged-response/8x12_t12_-0.2/` at the commit in `metadata.yaml`: `host_state.py` is the log psi for the verifier, a C++ library behind it is compiled on first use (needs g++ and NumPy), double precision. `research/hubbard-averaged-response/README.md` lists the commands, `research/hubbard-paired-response/` and `research/hubbard-backflow/` hold the training code (`pstart.py`, `pairtrain.py`). Code and checkpoint are Apache-2.0.

## Measurement

| run | samples | energy per site | result |
|---|---|---|---|
| `score`, seed 2 | 8,192 | -0.747142 ± 0.000180 | qualified, status warn |
| `score`, seed 1, planned for 32,768 samples, cut off by a machine restart | 16,384 | -0.747312 ± 0.000126 | no final line, so no gate results |

Warnings: rhat (max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0242); ess (ESS bulk 7639, tail 7734, IAT 1.04); modes (high-log|psi| chains 0.094 at +1.23, weight 1.1). All other gates pass.

The run used verifier v1.14.3 with one line changed as in [verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4), because with NetKet 3.22.4 the verifier skips its 256 burn-in sweeps on lattice models. Use a `--chunk-size` in the tens of thousands (we used 32768 with `--host-chunk 65536`): this state is slow when asked in small batches.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations against the from-scratch evaluation (output in `log.txt`).
- The verifier's two local-energy estimators agree on this state (largest difference 2.4e-10).
- The local energy of the averaged state from explicit hops with the package agrees with our research engine to 1e-10 per site on 6 configurations.
- The host's values along Metropolis chains agree with from-scratch evaluation to 2e-11, relative.
- Not run: the full-budget `score`, `score --second`, `ed-gate`. The state runs on the CPU, 1.49 hours for 8,192 samples on 4 cores. We haven't timed it on a GPU host.

## AI involvement

Claude sessions in Claude Code chose the order and the terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
