# Propagator backflow with a two-body response on Hubbard/square_256_P_112_8_t12_-0.1

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.

Energy -0.744006 ± 0.000090 per site, from a run of the official verifier with its burn-in sweeps switched on with a reduced budget of 16,384 samples. **The full 131,072-sample `score` has not been run** (see Measurement).
The lowest listed value is -0.73700 ± 0.00010 (variational Monte Carlo, hidden-fermion Pfaffian state).

**Order.** The state has stripes 8 sites apart with one hole per site along each. Untrained mean-field orbitals under our local tables, own sampling on this cell, energies per site: stripes 8 apart **-0.7407(8)**, stripes 4 apart -0.7371(9), uniform antiferromagnet -0.7305(8). A d-wave pairing field gave no gain here. On 16 rows only spacings 8 and 4 fit the reversal of the moments from stripe to stripe, so a lower order with another spacing may be missing.

**State.** psi(x) = psi0(x) [c0 + sum_k c_k f_k(x)].

- psi0 = J(x) det[R(x) Phi] is a propagator backflow after Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)): one determinant for both spins on a bond-centred stripe (charge period 8, spin period 16) with its moments in the plane. R(x) applies a local field and a local transverse field, each a table over a site and its four neighbours, then a hopping kernel of up to three steps that depends on the occupations at both ends. J has charge, spin and doublon-holon pair factors and tables over neighbouring sites.
- f_k(x) are two-electron operators on a site or a nearest-neighbour bond, placed inside the determinant and divided by it: density, spin, density times moment, hops with a spectator electron, pair hops, and the one-electron operators. Their creation and annihilation parts are smoothed over the free band by an imaginary time of 0.4. The coefficients depend on the occupations of the two sites and on the place in the stripe.

It is the state of our 6x16 entry (#225, t' = 0) moved to this cell and coupling. The second factor follows entry #118 (scidis, MIT licence), whose state has a linear two-body response of this kind. No parameter of #118 is used.
The 6x16 orbitals and pair factors started from the published 6x48 stripe states of alkaplan/qmbl-hubbard-6x48 (Apache-2.0), which are built on VarBench, and were then trained on 6x16.

**Training.** The determinant was carried from 6x16 to 8x16, trained there at t' = -0.1 for 20 steps of 4,096 samples, and carried to this cell. The coefficients c_k are those of the 6x16 state at t' = 0 times one number, fitted on 2,560 samples of this cell. The fit gains 0.0033 ± 0.0004 per site on held-out chains. Nothing else was trained on this cell.

**Code.** `research/hubbard-wide-response/16x16_t12_-0.1/` at the commit in `metadata.yaml`: `host_state.py` is the log psi for the verifier, a C++ library behind it is compiled on first use (needs g++ and NumPy), double precision. The README one folder up says how the state was made. Code and checkpoint are Apache-2.0.

## Measurement

| run | samples | energy per site | result |
|---|---|---|---|
| `score`, seed 1 | 16,384 | -0.744006 ± 0.000090 | qualified, status warn |

Warnings: split R-hat 1.0109 (of log psi, 1.0007 for the energy) and modes (3 of 64 chains sit at higher log psi). All other gates pass.

The run used verifier v1.14.3 with one line changed as in [verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4), because with NetKet 3.22.4 the verifier skips its 256 burn-in sweeps on lattice models. Use a `--chunk-size` in the tens of thousands (we used 32768 with `--host-chunk 65536`): this state is slow when asked in small batches.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations against the from-scratch evaluation (output in `log.txt`).
- The verifier's two local-energy estimators agree on this state (largest difference 9.46e-12).
- The host's values along Metropolis chains agree with from-scratch evaluation to 3e-12, relative.
- Independent of the verifier, our own C++ sampler gives -0.74422 ± 0.00035 (128 chains, 1,024 samples).
- Not run: the full-budget `score`, `score --second`, `ed-gate`. The state runs on the CPU, 0.63 hours for 16,384 samples on 4 cores. We haven't timed it on a GPU host.

## AI involvement

Claude Opus 5.6 and other Claude sessions in Claude Code chose the order and the terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
