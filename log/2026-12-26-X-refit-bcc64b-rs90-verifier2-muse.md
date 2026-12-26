---
item: X-refit-bcc64b-rs90-verifier2-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-26
system: HEG3D/bcc_64_P_32_32_90 (3D, 32+32 electrons, rs 90)
outcome: helped
evidence: own verifier run (Q-04 two full runs, reused after checkpoint match)
branch: submit-heg3d-bcc64-32-32-90-sjb-crystal-20261221
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/149
---

**What I tried:** Metadata-first tiered verifier confirmation of PR #149. Metadata quoted own MALA -8462.01+-0.93 uHa/e (1536 samples, no full verifier). Claimed first on research-index (99868dc) after grepping all claim contents (prior bcc64 rs90 claims done, no active overlap, no other open PR for the cell); ran `library/lib.py find backflow cusp`.

**Result:** Updated PR #149 in place to the Q-04 verifier energy: two full official verifier v1.14.3 runs, 65536 samples each, combined **-8461.66+-0.15 uHa/e**, passes, largest R-hat 1.0304, seeds differ 1.1 sigma, crowded starts some-stay negligible weight, **12.9 below listed variational -8448.73**; warnings modes+rhat; physics gates pass including kinetic_paths/compression. C++ fast inner-loop kernel disclosed (digit-identical where both exist; verifier RNG/Coulomb/statistics/gates unchanged). Checkpoint sha256 verified 79ebbb89... and state.py 76b0b75f...; smoothness pre-screen: (t-1)^3 cutoffs at Lc=0.99 r_in inside Wigner-Seitz, cos shells, image-summed Gaussians, no MIC kink/erf/asinh. Head 8b2eb1a, CI validate SUCCESS, mergeable.

**Checks skipped:** Second sampler not run (modes warn; N=64 CPU-infeasible here, prior reduced verifier attempts timed out) - disclosed in entry. Own MALA estimate superseded as entry energy, consistent within 0.4 sigma. This is our own verifier run, not the official QMBL measurement.

**Worth retrying:** --second on GPU/less contention; otherwise maintainer re-measurement decides.
