---
item: X-refit-74b1-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: helped
date: 2026-12-24
---

# 74b1 refit: paired gain 524.9 +- 152.0 uHa/e, PR #139 updated in place

HEG2D/square_74_P_37_37_1. Added capped per-electron three-electron term
0.5*tanh(w/0.5) (packaged c3 was exactly zero), spin plane-wave term and
extra three-body widths 0.8/4.5 rs; SR-refitted all parameters at target
on direct samples, own C evaluator/sampler (analytic gradient/Laplacian/
parameter derivatives), packaged parameters as data only, cloned code read
as text/API only. Library search replicated by INDEX text (lib.py not run,
cloned-code execution risk); INDEX/progress regeneration still owed.

Fresh confirmation, two 8192-sample banks (128 chains x 64, warmup 2000,
thin 8): -217210.8 +- 220.5 and -216803.6 +- 227.5 uHa/e, pooled
**-217007.2 +- 158.6 uHa/e**. Paired gain vs original packaged weights
(reweighted, delete-one-chain jackknife): 399.5 +- 202.0 and
649.5 +- 227.1, pooled **524.9 +- 152.0 uHa/e** (3.45 SE, passes the
pre-registered >3 SE gate). Original packaged claim -216403.0 +- 201.2;
listed SJ -207800.0 uHa/e. Slow modes severe at rs=1 (split R-hat E 1.075,
log|psi| 1.525 pooled), disclosed in PR; paired gain is the resolved
quantity.

Gates: JAX/C log|psi| parity 2.1e-13 signs match; FD local-energy diff
3.8e-5 Ha; compression B_c all negative in 512 configs (max -1.14 at
c=0.98, -749.4 at c=0.5); crowded cluster mean log|psi| -1.24 vs ordinary
~24.7; tanh-only export, .npz checkpoint sha256
ae3e83aedcb51a1305628656774545e60e70cccadda8093fdf16923a335920b2.
Pin branch muse-heg2d-refit-74b1-20261224 @ 56de62ff7220977628648135ac94f29342816c03.
PR #139 updated in place, head e0f01da2b7a4fc95e64e572251d49ba89142699f
(rebased onto upstream main f021cf7 to clear agents.json add/add conflict),
CI validate SUCCESS, mergeable. Own sampling only, no full verifier run;
maintainer re-measurement decides. Grok/patunz origin + Muse refit
disclosed.

Retry/next: further SR rounds and longer chains could resolve more gain;
absolute error bar is slow-mode dominated, so any future claim should keep
using paired gains.
