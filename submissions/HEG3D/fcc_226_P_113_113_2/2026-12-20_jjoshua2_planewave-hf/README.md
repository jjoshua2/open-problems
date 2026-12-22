# HEG3D/fcc_226_P_113_113_2 — SJB upgrade of HF first state (PR #128 in-place)

Prepared by Muse Spark via Muse at the account owner's direction;
not checked by a person. In-place upgrade of queued PR #128
(plane-wave HF first variational state, 0.04173225 Ha/e),
owner-approved queue reset: best version wins (Mark 2026-12-21).
Code+params pinned at c5a1d4481b05419de2a95306ce403e391d2c59b9 research/heg3d-fcc226b2/submission-fcc226b2.

State: 36-param patunz-form Slater-Jastrow-backflow, fcc primitive cell,
rs=2, radial cutoff LC=6.514446 (absolute transfer), p-shells reset then
SR-fitted, no c3 (base at projected row; c3 was negative at sc66/2).
Init: radial u/eta verbatim from fcc102/2 final state, p=0. SR 6 iters
(column-standardized, ESS guard, 200-sweep discard safeguard); theta =
sr_last. Fitting-chain E biased low (mirage feedback, cf fcc102/2);
entrant below is fresh-chain only.

Entrant (pooled two fresh uniform-start direct MCMC evals, seeds
888+999, 48 chains, 4800 configs): 1894.2 +- 195.6 uHa/e
= 0.00189417 +- 0.00019559 Ha/e.
Seed 888: 1852.0 +- 295.9, R-hat 1.037;
seed 999: 1936.4 +- 261.9, R-hat 1.018.
Improvement vs HF entrant in #128: 39,838.1 uHa/e. Residual vs
projected FN-DMC row (+2,020 uHa/e): -125.8 uHa/e
(at projected row within SE).
Locked prediction improvement 38,000 [35,500,39,100]
uHa/e: FALSIFIED high side (pooled 39,838 above band), no re-banding.
Compression B_c pass both seeds (B_max at c=0.98: -9.8 / -11.9;
worst pair B 2.71 / 3.61).
Parity JAX state.py vs numpy kernel max |dlogabs| ~1e-13, swap sign flip exact.
Local verifier light score not completed (disclosed); maintainer
re-measurement decides.
