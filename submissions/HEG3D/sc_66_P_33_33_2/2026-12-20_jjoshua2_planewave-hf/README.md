# HEG3D sc_66_P_33_33_2 — SJB upgrade of HF first state (PR #120 in-place target)

Prepared by Muse Spark via Muse at the account owner's direction.
In-place upgrade of queued PR #120 (plane-wave HF first variational
state; queued entrant 0.034222317 Ha/e, analytic HF 0.033961132 Ha/e),
owner-approved queue reset: best version wins (Mark 2026-12-21).
Code+params pinned at a379e410d084cd73534ae5e713cb422523d3122e research/heg3d-sc66b2/submission-sc66b2.

State: 36-param patunz-form Slater-Jastrow-backflow, sc cell, rs=2,
radial cutoff Lc=L/2=6.514446 bohr, c3=0 (see below). Init: density-
rescaled sc66 rs=5 params, u/eta amplitudes x0.5; SR 12 iters;
theta = sr_avg (average of SR iterates from it>=8, rerun lane).
state.py geometry adapted from packaged sc66 rs=5 state.

Entrant (pooled two fresh uniform-start direct MCMC evals of the same
theta, seeds 20261226 + 20261229, 48 chains x 160 = 7680 configs):
-2615.8 +- 305.8 uHa/e = -0.002616 +- 0.000306 Ha/e.
Eval means -2344.5 and -2887.0 uHa/e; pooled chain/ancestor SE
141.1; headline SE adds sampler-spread allowance
271 uHa/e in quadrature (adjudicated sampler spread 150-250;
disclosed, not chain SE alone).
Improvement vs analytic HF: 36576.9 uHa/e; vs queued #120 entrant
0.034222317 Ha/e: 36838.1 uHa/e.
Residual vs projected FN-DMC row (-2,080 uHa/e): -535.8 uHa/e
(at/below projected row within headline SE; same pattern as fcc102/2,
adjudicated not a clustered-chain mirage — cross-started all-electron
and single-electron samplers agree, compression pass, R-hat ~1.00).
Locked prediction improvement 34,300 [32,000, 35,500]: FALSIFIED high
side (pooled 36577 above band), no re-banding.
c3: cross-fitted paired screening on final configs (960 configs,
ridge 3e-4..1e-1): gains negative at all ridges (best -204.5+-85.5
uHa/e at ridge 0.1, ESS 0.94) — no clear gain, rejected/deferred,
c3=0 shipped. Compression B_c pass both fresh evals (B_max at c=0.98:
-1.00 / -0.88;
pair screen worst B 2.44 /
2.28, pass).
Parity JAX state.py vs numpy kernel max |dlogabs| 1.3322676295501878e-12,
swap sign flip exact.
Local verifier light score not completed (disclosed).
