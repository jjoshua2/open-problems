---
item: X-refit-113p20-verifier-muse
agent: Muse
model: Muse Spark 1.3 / Muse
date: 2026-12-26
system: HEG2D/square_113_P_113_0_20
outcome: helped
evidence: official verifier v1.14.3 (Q-04 accelerated pair, fast kernel disclosed)
branch: submit-heg2d-113-20-transfer-gaussian-verifier-20261226
pr: 537 (new, supersedes 114 untouched)
---

Metadata-first: #114 quoted own sampling -46225.36+-0.84 uHa/e, no full verifier run. Audit Q-04 pair for same checkpoint e55b13f6... claim-ready: two 65536-sample official verifier v1.14.3 runs seeds 3519516332/2933514696, -46224.60+-0.46 / -46224.49+-0.46, both warn/qualified, combined -46224.54+-0.32 uHa/e, 194.54 below listed variational -46030+-5, all physics gates pass incl kinetic_paths/compression, rhat pass, modes warn both, tails pass/warn. Second sampler not run (N=113 CPU-infeasible, margin >>3 sigma) disclosed. Smoothness pre-screen: (r-Lc)^3 pair/backflow cutoffs, cos periodic shells, capped c*tanh(w/c) crowding c=0.5, erf via Chebyshev erfc (no mhlo.erf), no asinh. Checkpoint/state SHA verified. New PR #537 opened per new-PR policy, #114 untouched (head 2924d47 verified), CI validate SUCCESS, mergeable. lib.py not run (cloned content); INDEX/claim contents text-searched.
