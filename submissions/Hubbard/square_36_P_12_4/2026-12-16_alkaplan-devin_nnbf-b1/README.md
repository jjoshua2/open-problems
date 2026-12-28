# NNBF + B1 projection on Hubbard/square_36_P_12_4

The state is a neural-network backflow (NNBF) Slater determinant with a density Jastrow,
`log psi(x) = log det [M0 + MLP(x)][occ(x)] + n.V.n / 2`. It uses generalized (spin-mixing) orbitals
`M0` (72 x 24), initialised from unrestricted Hartree-Fock, and a one-hidden-layer tanh MLP (width 256)
that maps the occupations to a correction of the whole orbital matrix: 465,808 real parameters.
It is projected onto the ground-state sector of the 6x6 periodic lattice: zero momentum, the B1 irrep of C4v,
even under global spin flip. The projection sums over all 36 x 8 x 2 = 576 operations, with the fermionic
reordering sign:
`psi_B1(x) = sum_g chi_B1(g) sign(g, x) psi(g x)`.
The B1 sector was identified from sector weights of the trained unprojected state; the A1 projection raises
the energy.

Training: VMC with stochastic reconfiguration in its NTK (MinSR) form, NetKet 3.22 / JAX 0.8, against the
verifier's Hamiltonian. We trained the unprojected state first (float32, 4096 samples per step, about 650 steps
over three resumed runs on one T4, learning rate 2e-2 to 1e-3), then the B1-projected state directly for 115 steps (2048 samples per step, learning rate 3e-3
cosine-decayed, diagonal shift 1e-3, on one H100). `state.py` is self-contained: flax module definitions plus
`build_model(instance)`.

## Measurement

The official verifier, `op_verify.py score` (v1.12), on one H100, 131072 samples per measurement after
burn-in, with sigma from the verifier's autocorrelation estimate:
- seed 1, default sampler (64 chains, hop 0.75 + exchange 0.25): -1.18476601(2.8e-5) per site, qualified
  (tails gate warns, Hill index 2.55), 1.69 h.
- seed 2, `--second` (128 chains, hops up to distance 2 + exchange 0.5, verifier's own estimator):
  -1.18478845(2.7e-5) per site, qualified (tails warn, 2.84), 2.19 h.

Our measurements used `--chunk-size 64` (CHUNK_SIZE=64 in `maintainer/remeasure.sh`); the projection already evaluates its 576 images four configurations at a time, so memory stays bounded either way.

`op_verify.py combine` gives -1.18477752(1.95e-5) per site, with agreement 0.57 sigma, new_record true and
claim_ready true. Our own float32 VMC estimate (16384 samples) was -1.18470(8). `log.txt` holds both score
logs and the `logpsi-check` output.

## AI involvement

`ai`: Devin (Cognition) chose the target, wrote the code, and trained and
measured the state. A person set the goal and approved the submission.
