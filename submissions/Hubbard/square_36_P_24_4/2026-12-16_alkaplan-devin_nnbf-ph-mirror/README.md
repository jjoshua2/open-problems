# NNBF B1 projected, particle-hole mirror (Devin) on Hubbard/square_36_P_24_4

On a bipartite periodic lattice with even L, `c_i -> eta_i c_i^dag` (eta_i = +-1 by sublattice) maps the 24 + 24
Hubbard model onto the 12 + 12 one: hopping is unchanged and `U n_up n_dn -> U n_up n_dn - U N + U L`, so
`H(24+24) = H(12+12) + U (L - N_12) = H(12+12) + 48` on 6x6, U = 4. The mirror of a 12 + 12 state is
`psi'(y) = s(1-y) psi(1-y)`, with `s(x) = (-1)^(sum of x coordinates over occupied orbitals)` in the verifier's
ordering (spin-orbital a = sigma*36 + i, site i = x*6 + y).

`ph_state.py:build_model` wraps this repository's locally scored `Hubbard/square_36_P_12_4` state (`state/`,
state_hash `9437013a343bdf40`): `base_state.py` is a byte-identical copy of `state/state.py`, and
`state_ph.msgpack` holds `state/state.msgpack`'s parameters nested under the mirror's `base` submodule (written
by `check_ph.py`, which also checks `E_loc'(1-x) - E_loc(x) = 48` on sample configurations). Framework flax; no
environment variables; the state_hash covers parameters only, so it equals the 12 + 12 state's.

**Official verifier scores** (`op_verify.py score`, verifier commit d512739, 131072 samples each, one H100 80GB):

| measurement | E/site | wall | status |
|---|---|---|---|
| seed 21, first sampler (`--chunk-size 64`) | 0.14856341 ± 0.0000324 | 2.84 h | warn, qualified True |
| seed 24, `--second` (`--chunk-size 1024`) | 0.14859359 ± 0.0000268 | 0.81 h | pass, qualified True |
| `combine` | **0.14858133 ± 0.0000207** | | verified, claim_ready, first_state_candidate; agreement 0.72 sigma |

The CP-AFQMC/UHF projected row lies above this energy, so the claim pairs a first-sampler run with `--second`.
Seed 22, a second first-sampler run (0.14857068 ± 0.0000277), and its
combine with seed 21 (0.14856761 ± 0.0000211) are kept in `results/` for completeness.
The instance has no variational row yet. First-sampler runs warn on `tails` (Hill index 2.76, 2.77; pass level 3,
warn only); the `--second` run passes every gate.

These are local runs of the official verifier; QMBL re-measures every entry itself.

Code, checkpoint, score cards, scored manifest and logs: [alkaplan/qmbl-hubbard-6x6/ph-nf48](https://github.com/alkaplan/qmbl-hubbard-6x6/tree/518bb45c860c41193e6c230aa1db1daf732a3b91/ph-nf48).
The verifier output is in `log.txt`. Re-run instructions, including the environment and `--chunk-size` notes, are in
the release README.

## AI involvement

Devin (Cognition AI) wrote the code, trained and measured the state. Alex Kaplan set the goal and approved the
submission.
