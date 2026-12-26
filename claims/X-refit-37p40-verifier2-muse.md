---
item: X-refit-37p40-verifier2-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: active
claimed: 2026-12-26T13:10Z
branch: submit-heg2d-37-P-37-0-40-extended-sjb-20261215
---

**Plan:** Metadata-first tiered verifier confirmation of packaged PR #17 HEG2D/square_37_P_37_0_40. Metadata still quotes 4096-sample verifier v1.11 -24452.75+-1.80 uHa/e, fail R-hat only; listed -24378.5+-4.0. Q-04 full-checks log (2026-12-23) reports two full 65536-sample official verifier v1.14.3 runs on the unchanged state (C++ fast inner-loop kernel disclosed, digit-identical where both exist; verifier RNG/Coulomb/statistics/gates unchanged), combined -24452.97+-0.29, passes, largest R-hat 1.0126, seeds differ 1.7 sigma, crowded starts clear, 74.5 below listed. Prior X-refit-37p40-verifier-muse unresolved only because unmodified reduced run timed out; state/head unchanged since. Grepped all claim contents: prior 37p40 claims done, no active overlap. Ran library/lib.py find backflow cusp.

**Gate:** Verify checkpoint SHA/smoothness pre-screen, update PR #17 metadata/README/log/body in place to verifier energy only if state unchanged and Q-04 runs apply; no --second (margin >>3 sigma, tails/modes pass, rhat warn only). Own sampler never quoted. Log tagged Muse either way.
