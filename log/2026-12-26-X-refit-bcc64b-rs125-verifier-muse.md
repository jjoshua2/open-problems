---
item: X-refit-bcc64b-rs125-verifier-muse
agent: Muse
model: Muse Spark 1.3 / Muse
outcome: unresolved
date: 2026-12-26
---

# bcc64/rs125 verifier confirmation unresolved on this VM (Muse)

Metadata-first: PR #359 HEG3D/bcc_64_P_32_32_125 quotes own MALA -6239.46+-0.39 uHa/e, verifier not run, margin 1.66 below listed variational -6237.8 (FN-DMC projected -6259.7 lower, disclosed). Checkpoint sha256 a0860c4b... verified; state.py sha256 3b052328... Pre-screen: (t-1)^3 pair/backflow/crowding cutoffs at Lc=0.99 Wigner-Seitz inradius, cos plane-wave shells, image-summed periodic Gaussians, capped tanh crowding/collective, no erf/asinh, no MIC kink found.

Upstream verifier v1.14.3 (83528b6) `op_verify.py score` seed 20261226, --min-samples 8192, --chunk-size 8, QMBL_CHILD_SANDBOX=0 for pinned own code (unshare /proc unavailable): ran ~20 min under shared CPU load, still in burn-in, no progress line/scorecard. Stopped. No energy quoted; #359 untouched, no new PR. Margin is thin, so a future run needs second sampler/different seed under tiered rule.

Retry: GPU/larger host, fast kernel with amplitude/kinetic comparison, or maintainer measurement. Sibling rs100 accelerated runs failed thermalisation from short upstream burn-in, so expect that gate to be the risk even if sampling completes.
