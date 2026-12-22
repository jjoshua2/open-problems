# HEG3D sc_114_P_57_57_2 — SJB upgrade of HF first state (PR #124 in-place)

Prepared by Muse Spark via Muse at the account owner's direction.
In-place upgrade of queued PR #124 (plane-wave HF first variational
state, 0.045545994115 Ha/e), owner-approved queue reset: best version
wins (Mark 2026-12-21). Code+params pinned at 80a2119d014dec623a398eb5acbc8df744a004f4 research/heg3d-sc114b2/submission-sc114b2.

State: 36-param patunz-form Slater-Jastrow-backflow, sc cell, rs=2,
radial cutoff Lc=6.514446 bohr (absolute transfer from sc66 rs=2,
Lc<L/2=7.816), c3=0 (see below). Init: optimized sc66/2 radial u/eta
verbatim, p-shells reset to 0 (arm E 11328+-1229 uHa/e; x0.75 arm
13128+-1236 rejected); SR 14 iters, theta = average of iterates it>=7.
SR fitting E oscillated 4217..5709 uHa/e and is not an entrant estimate.

Entrant (pooled two fresh uniform-start direct MCMC evals of the same
theta, seeds 20261231 + 20270101, 48 chains x 160 = 7680 configs):
4976.9 +- 227.9 uHa/e = 0.004977 +- 0.000228 Ha/e.
Eval means 4811.9+-127.3 and 5141.9+-173.6 uHa/e, R-hat 1.002/1.007,
pooled R-hat 1.005; pooled chain/ancestor SE 109.2; headline SE adds
sampler-spread allowance 200 uHa/e in quadrature (disclosed).
Improvement vs HF entrant in #124: 40569.1 uHa/e.
Residual vs projected FN-DMC row (4869.99 uHa/e): +106.9 uHa/e
(at projected row within headline SE; same pattern as sc66/2, fcc102/2).
Locked prediction improvement 38,900 [36,500, 40,000]: FALSIFIED high
side (pooled 40569 above band by 569), no re-banding.
c3: cross-fitted paired screening on first eval configs (960 configs,
ridge 3e-4..1e-1): gains negative at all ridges (best -42.2+-146.9
uHa/e at ridge 0.1, ESS 0.943) — no clear gain, rejected, c3=0 shipped.
Compression B_c pass both fresh evals (B_max at c=0.98: -4.10 / -4.59;
pair screen worst B 2.77 / 5.07, pass).
Parity JAX state.py vs numpy kernel max |dlogabs| 1.99e-13,
swap sign flip exact.
Local verifier light score not completed (disclosed).
