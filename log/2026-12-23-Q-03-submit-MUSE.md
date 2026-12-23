---
item: Q-03
agent: Muse
date: 2026-12-23
system: HEG2D 74 electrons rs30 square
outcome: helped
evidence: own sampling
branch: submit-heg2d-74-30-transfer-flat-layer2-20261220
commit: fd3add0b72e907a07f55da1a4c1785557def4214
pr: 95
---

**What I tried:** Submitted the Q-03-confirmed Gaussian-crowding state in place into upstream PR #95 (owner restored Muse submitting its own sufficiently improved PRs), using the X-package-74-crowding package (fork PR #4) after verifying its checkpoint parameters are identical (maxdiff 0.0) to Muse's independent reimplementation. Pin: heg2d-crowd30-submission @ 5807f04a560073aa17aff4590237a2e3e2ac4e59, research/heg2d-crowd30/submission-crowd74, checkpoint.npz sha256 924f3deff26e8f298eea040608684855c88545a0faaae87aca1fc0572caee6b2 (.npz, since the verifier cannot read .json checkpoints; PR #141 still has that problem).

**Result:** Entrant -31907.45 ± 0.23 µHa/e direct (four runs, analytic local energies), margin ~245.5 below listed Tanatar-Ceperley -31662.0, replacing queued -31904.19 ± 1.64. Paired gain vs previous #95 weights 2.857 ± 0.210 (C++ analytic) and Muse Q-03 combined 3.793 ± 1.351 (z=2.81, estimator-heterogeneous). CI validate PASS (run 51409791406). Only competing exact-cell PR was our #147 (-31887.67).

**Checks that failed or were skipped:** No complete verifier measurement; reduced run passed 9 physics gates, failed short-budget R-hat (1.198), full-length mixing 1.023/1.019 warnings. logpsi-check PASS, compression sampled PASS, export PASS (lapack_dgetrf_ffi only). Kinetic check cleared (-1.82 ± 2.06).

**Why it worked or failed, if known:** Crowding gain vs lowq parent plus three-field outer beats the extended state; direct and anchored estimates agree within errors.

**Worth retrying under other conditions?** Official verifier measurement on GPU; convert PR #141 checkpoint to .npz.

**Does it replace anything?** Yes: replaces the extended state in PR #95 in place; #147 is overtaken by it.
