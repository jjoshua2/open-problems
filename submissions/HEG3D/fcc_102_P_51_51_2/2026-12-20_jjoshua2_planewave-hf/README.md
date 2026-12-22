# HEG3D fcc_102_P_51_51_2 — SJB upgrade of HF first state (PR #126 in-place target)

Prepared by Muse Spark via Muse at the account owner's direction.
In-place upgrade of queued PR #126 (plane-wave HF first variational
state, 0.03870782348712956 Ha/e), owner-approved queue reset: best
version wins (Mark 2026-12-21). Code+params pinned at
b8827a4cdb04a3dfa8a3e2a817143d86f187c6dc research/heg3d-fcc102b2/submission-fcc102b2.

State: 36-param patunz-form Slater-Jastrow-backflow, fcc primitive cell,
rs=2, radial cutoff LC=6.514446 (absolute transfer from sc66 rs=2),
p-shells reset then SR-fitted, no c3. Init: sc66/2 x0.5 radial u/eta
verbatim, p=0. SR 6 iters stopped (fitting-chain mirage feedback);
theta = sr_last.

Entrant (pooled two fresh uniform-start direct MCMC evals, seeds 888+999,
48 chains, 6000 configs): 756.2 +- 227.0 uHa/e = 0.000756 +- 0.000227 Ha/e.
Improvement vs HF entrant in #126: 37,951.7 uHa/e. Residual vs projected
FN-DMC row (+810 uHa/e): -53.8 uHa/e (at projected row within SE).
Single-seed final (999): 567.1 +- 255.9, R-hat 1.009.
Locked prediction improvement 36,300 [34,000,37,300]: FALSIFIED high side
(pooled 37,952 above band), no re-banding.
Compression B_c pass (max -4.3 at c=0.98, worst pair B 2.80).
Parity JAX state.py vs numpy kernel max |dlogabs| 1.3e-13, swap sign flip exact.
Mirage adjudication: single-electron audit mean 862, FD eloc diff -4.6,
S(Gmin)=0.187 no clustering. Local verifier light score not completed (disclosed).
