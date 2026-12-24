# Paired propagator backflow with a two-body response on Hubbard/square_256_P_112_8_t12_-0.3

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.

Energy -0.743157 ± 0.000111 per site, from a run of the official verifier with its burn-in sweeps switched on with a reduced budget of 16,384 samples. **The full 131,072-sample `score` has not been run** (see Measurement).
The lowest listed value is -0.73752 ± 0.00004 (variational Monte Carlo, hidden-fermion Pfaffian state).

**Order.** The state has stripes 4 sites apart with half a hole per site along each, and a d-wave pairing field. Untrained mean-field orbitals under the same local tables, own sampling on this cell, energies per site:

| order | without pairs | with d-wave pairs |
|---|---|---|
| **stripes 4 apart** | -0.7346(8), trained -0.7370(3) | **-0.7406(4)**, from the trained orbitals |
| uniform antiferromagnet | -0.7346(7) | -0.7345(11), on 16x8 |
| stripes 8 apart, one hole per site | -0.7274(9) | not tried |

So pairs decide it: they gain about 0.004 with half-filled stripes and nothing without stripes. Chen et al. ([arXiv:2610.30321](https://arxiv.org/abs/2610.30321)) find half-filled stripes 4 apart with d-wave pairs at t' = -0.2.

**State.** psi(x) = J(x) Pf[R(x) F R(x)^T] [c0 + sum_k c_k f_k(x)].

- F is the pair function of a one-body Hamiltonian with stripes and a d-wave field. On this cell some occupied levels lie on the nodes of that field, where the pair amplitude would be infinite, so it is capped.
- R(x) = P_x B(x) E(x) is a propagator backflow after Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)). E(x) multiplies each site by a field, mixes the two spins and hops to the four neighbours, with tables over the occupations of a site and its neighbours. B(x) hops up to four sites away, its short-range part depends on the occupations at both ends. J has charge, spin and doublon-holon pair factors and one table over a site and its four neighbours. All sites share the tables.
- f_k(x) are two-electron operators on a site or a nearest-neighbour bond, placed inside the Pfaffian and divided by it, with their creation and annihilation parts smoothed over the free band by an imaginary time of 0.4. The coefficients depend on the occupations of the two sites and on the place in the stripe. A linear two-body response of this kind was used in entry #118 (scidis, MIT licence) on a determinant. No parameter of #118 or of any other entry is used here.

**Training.** Stochastic reconfiguration with the MARCH update: 70 steps without pairs on 16x8, 30 on this cell, then 30 steps with pairs on 16x8 and 10 on this cell (-0.74005 per site without the response). The coefficients c_k are one linear fit on 3,584 samples of this cell. It gains 0.0028 ± 0.0002 per site on held-out chains. The coefficients of the 16x8 cell times a single number already gain 0.0025 ± 0.0004.

**Code.** `research/hubbard-paired-response/16x16_t12_-0.3/` at the commit in `metadata.yaml`: `host_state.py` is the log psi for the verifier, a C++ library behind it is compiled on first use (needs g++ and NumPy), double precision. `research/hubbard-paired-response/README.md` says how the response was fitted, `research/hubbard-backflow/` holds the training code (`pstart.py`, `pairtrain.py`). Code and checkpoint are Apache-2.0.

## Measurement

| run | samples | energy per site | result |
|---|---|---|---|
| `score`, seed 1 | 16,384 | -0.743157 ± 0.000111 | qualified, status warn |

Warnings: split R-hat 1.0126 (of log psi, 1.0010 for the energy), Hill tail index 2.60, and modes (6 of 64 chains sit at higher log psi). All other gates pass.

The run used verifier v1.14.3 with one line changed as in [verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4), because with NetKet 3.22.4 the verifier skips its 256 burn-in sweeps on lattice models. Use a `--chunk-size` in the tens of thousands (we used 32768 with `--host-chunk 65536`): this state is slow when asked in small batches.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations against the from-scratch evaluation (output in `log.txt`).
- The verifier's two local-energy estimators agree on this state (largest difference 6.82e-12).
- The host's values along Metropolis chains agree with from-scratch evaluation to 7e-11, relative.
- Independent of the verifier, our own C++ sampler gives -0.7441 ± 0.0010 (128 chains, 512 samples).
- Not run: the full-budget `score`, `score --second`, `ed-gate`. The state runs on the CPU, 4.32 hours for 16,384 samples on 4 cores. We haven't timed it on a GPU host.

## AI involvement

Claude Opus 5.6 and other Claude sessions in Claude Code chose the order and the terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
