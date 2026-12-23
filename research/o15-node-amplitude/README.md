# O-15: nodal vs amplitude parts of a backflow gain

Research only. Library searched first by text search of library/ (moved-node-backflow-and-pairing, motion-amplitude-interaction-law, node-and-amplitude-optimization-order, backflow-for-large-cells); the cloned library/lib.py was not run because the cloned content tripped an execution-risk check. No O-15 entry in FAILED.md, OVERTAKEN.md or log/ at claim time.

## Main point: the naive four-corner split is ill-defined

For a backflow map Y(X), the obvious corners
  node-only:      sign(D(Y)) |D(X)| J(X)
  amplitude-only: sign(D(X)) |D(Y)| J(X)
are discontinuous across the moved (resp. old) nodal surface wherever the
retained amplitude does not vanish there. A discontinuous wavefunction is
not in H^1: its kinetic energy is infinite. Smoothing the sign,
tanh(D(Y)/eps)|D(X)|J, the kinetic energy diverges like C/eps with
C proportional to the surface integral of |D(X)J|^2/|grad D(Y)| over the
moved node. 1D exact demo (psi=tanh(x/eps)exp(-x^2/2), normalised kinetic):
eps 0.2/0.1/0.05/0.025 -> 2.56/4.44/8.20/15.72, i.e. ~0.39/eps.
So "how much of the gain is nodal" has no answer as a difference of two
variational energies with one part frozen exactly. Any finite answer
smuggles in a regularisation (smoothing width, interpolation path, or a
nodal-distance cutoff), and the split depends on it.

## Operational replacement: path derivative binned by node distance

Along Psi_t = D(X + t delta(X)) J(X), t in [0,1],
  dE/dt = 2 Cov(E_L, O_t),  O_t = delta . grad_Y log D(Y)  (a.e.)
Bin the covariance contribution by node-distance proxy |D(Y)|/|grad D(Y)|.
This is well defined, sums exactly to dE/dt, and the fraction from the
nearest q of configurations is a stated-regularisation nodal share.

Toy test (o15.py, seed 20261223): N=3 polarized, 2D harmonic trap + Coulomb,
D=det[1,x,y]exp(-sum r^2/2), J=exp(-0.35 sum 1/(1+r_ij)),
delta_i = a sum_j (x_i-x_j) exp(-r_ij^2), direct MCMC, FD local energy.
- a=+0.18 (energy rises 6.8196+-0.0062 -> 6.9074+-0.0122 Ha): nearest-decile
  share of dE/dt is 0.37-0.42 across t; nearest 5% share 0.26-0.31;
  nearest quartile 0.57-0.61. The derivative is strongly node-concentrated
  even though O_t is an amplitude-like log derivative a.e.
- a=-0.15 (small gain, E 6.8196 -> 6.8088+-0.0097): dE/dt crosses zero
  along the path and the binned shares blow up / change sign (nearest-decile
  share -0.34 at t=0.5, +1.72 at t=0.75). Shares of a near-zero total are
  meaningless; report absolute binned contributions, not fractions, when
  |dE/dt| is small.

## Recommendation for real cells
Do not quote a nodal percentage from frozen-corner energies. Instead, on a
saved bank along the backflow-strength path, report dE/dt contributions in
node-distance bins (absolute, with the cutoff stated), or equivalently the
cumulative contribution curve. Expect a large near-node share; that is a
property of the log-derivative estimator near nodes, not proof the gain is
"nodal" in the fixed-node sense. A fixed-node DMC comparison remains the
only clean nodal-energy measure.

Files: o15.py (a=+0.18), o15_neg.py (a=-0.15), results.json, results_neg.json.
Repeat: OPENBLAS_NUM_THREADS=1 python3 o15.py  (~4 min)
