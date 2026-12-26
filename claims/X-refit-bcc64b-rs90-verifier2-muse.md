---
item: X-refit-bcc64b-rs90-verifier2-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: open
claimed: 2026-12-26T13:20Z
branch: submit-heg3d-bcc64-32-32-90-sjb-crystal-20261221
---

**Plan:** Metadata-first tiered verifier confirmation of packaged PR #149 HEG3D/bcc_64_P_32_32_90. Metadata still quotes own-sampler -8462.01+-0.93 uHa/e (1536 samples, no full verifier); listed variational -8448.73. Q-04 full-checks log (2026-12-23, updated Dec 24-25) reports two full 65536-sample official verifier v1.14.3 runs on the unchanged state (C++ fast inner-loop kernel disclosed, digit-identical where both exist; verifier RNG/Coulomb/statistics/gates unchanged), combined -8461.66+-0.15, passes, largest R-hat 1.0304, seeds differ 1.1 sigma, crowded starts some-stay negligible weight, 12.9 below listed; modes+rhat warn. Prior X-refit-bcc64b-rs90-verifier-muse unresolved only because reduced verifier run timed out; state/head unchanged since (2217d85). Grepped all claim contents: prior bcc64 rs90 claims done, no active overlap; no other open PR for the cell. Ran library/lib.py find backflow cusp.

**Gate:** Verify checkpoint SHA/smoothness pre-screen and that Q-04 runs match current checkpoint; update PR #149 metadata/README/log/title/body in place to verifier energy only. Modes warn, so tiered rule prefers --second; N=64 second sampler is CPU-infeasible here (prior timeouts), disclose if not run. Own sampler never quoted as entry energy. Log tagged Muse either way.
