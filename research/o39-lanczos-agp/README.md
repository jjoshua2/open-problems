# O-39: Lanczos-step host state around AGP / Slater-Jastrow amplitudes (Hubbard)

Research only. No entry, no PR. Own implementation (`agp_lanczos.py`, `cost.py`),
exact Hilbert-space evaluation on small periodic Hubbard clusters, U=8, t=1.
Library search first: F-133 (sign-free Gutzwiller failure), library idea
`lanczos-steps-on-lattice-states` (3x3 step removes ~40% of gap, sector warning),
formula `hubbard-hamiltonian-convention`. This adds: AGP and Slater-Jastrow hosts
optimized exactly, doped 12-site cell, split T/V Krylov basis, and the
amplitude/scoring cost measurement.

## Checks
- AGP amplitude det F[U,D] vs explicit pair-creator action (N=4, m=2):
  ratio -1 exactly (global sign), std 1.6e-16.
- Product-basis H action vs explicit full-Fock H (3x2): max diff 5e-15.
- Exact ground 3x3 4+4: -0.80936840/site, matches F-133's -0.8094.

## Results (exact, per site; closure = fraction of host gap removed)
See `results_exact.json`. Headlines in the log entry on research-index.

## Cost
`cost.py`: synthetic AGP host at 8x48 filling, N=36..400. One Lanczos amplitude
needs the host local energy: all connected hop ratios via rank-1 determinant
updates, O(n_conn * m) flops on top of one m x m inverse, n_conn ~ 2.15 N at
this filling, so per-sample cost is a small multiple (~4-6x in NumPy timing,
noisy under contention) of a host local-energy evaluation, not O(N) times.
In MCMC a proposed move needs E_L at the proposed config: marginal
O(n_conn*m + m^2) vs host move O(m) + accept update O(m^2), i.e. roughly
n_conn/m ~ 4.3x the accept-update cost per move. Scoring 65,536 samples at
N~384 with the NumPy E_L timing (~7 ms, single thread, contended) is ~8 min,
far inside a 4 GPU-hour budget; a compiled kernel is much faster.
Training gradients through the Lanczos factor are the open cost: d/dtheta of
log|1+alpha E_L| needs derivatives of E_L, i.e. connected-config derivative
ratios, roughly another n_conn factor on the derivative part unless the
host parameters are frozen and only alpha (and split T/V weights) are trained
by linear Ritz on sampled moments.

## Repeat
OPENBLAS_NUM_THREADS=2 python3 agp_lanczos.py   # exact clusters
OPENBLAS_NUM_THREADS=1 python3 cost.py          # cost scaling
