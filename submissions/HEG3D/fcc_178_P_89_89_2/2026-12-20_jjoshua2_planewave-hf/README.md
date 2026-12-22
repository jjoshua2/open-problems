# HEG3D/fcc_178_P_89_89_2 — SJB upgrade of HF first state (PR #127 in-place)

Prepared by Muse Spark via Muse at the account owner's direction;
not checked by a person. In-place upgrade of queued PR #127
(plane-wave HF first variational state, 0.05012579 Ha/e),
owner-approved queue reset: best version wins (Mark 2026-12-21).
Code+params pinned at 941876ffcc433bceba1e9dcbdbe2be9f9b98fe52 research/heg3d-fcc178b2/submission-fcc178b2.

State: 36-param patunz-form Slater-Jastrow-backflow, fcc primitive cell,
rs=2, radial cutoff LC=6.514446 (absolute transfer), p-shells reset then
SR-fitted, no c3 (base at projected row; c3 was negative at sc66/2).
Init: radial u/eta verbatim from fcc102/2 final state, p=0. SR 6 iters
(column-standardized, ESS guard, 200-sweep discard safeguard); theta =
sr_last. Fitting-chain E biased low (mirage feedback, cf fcc102/2);
entrant below is fresh-chain only.

Entrant (pooled two fresh uniform-start direct MCMC evals, seeds
888+999, 48 chains, 4800 configs): 8758.7 +- 190.3 uHa/e
= 0.00875874 +- 0.00019032 Ha/e.
Seed 888: 8817.1 +- 233.5, R-hat 1.018;
seed 999: 8700.3 +- 305.3, R-hat 1.024.
Improvement vs HF entrant in #127: 41,367.0 uHa/e. Residual vs
projected FN-DMC row (+8,920 uHa/e): -161.3 uHa/e
(at projected row within SE).
Locked prediction improvement 39,400 [37,000,40,500]
uHa/e: FALSIFIED high side (pooled 41,367 above band), no re-banding.
Compression B_c pass both seeds (B_max at c=0.98: -8.7 / -7.4;
worst pair B 3.06 / 5.36).
Parity JAX state.py vs numpy kernel max |dlogabs| ~1e-13, swap sign flip exact.
Local verifier light score not completed (disclosed); maintainer
re-measurement decides.
