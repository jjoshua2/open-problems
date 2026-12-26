---
item: X-refit-bcc64p-rs90-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-26T13:25Z
branch: submit-heg3d-bcc64-64-0-90-sjb-crystal-20261224
---

**Plan:** Metadata-first tiered verifier confirmation of packaged PR #250 HEG3D/bcc_64_P_64_0_90. Metadata/body still quote own-sampler -8456.95+-1.43 uHa/e (768 MALA configs, no full verifier); listed variational -8450.26. Q-04 full-checks log and claims/Q-04-bcc64p-rs90.md report two full 65536-sample official verifier v1.14.3 runs on the unchanged state, combined -8456.31+-0.16, passes, largest R-hat 1.0276, seeds differ 0.9 sigma, crowded starts clear, 6.0 below listed; modes+rhat warn. Grepped all 480 claim contents: prior bcc64p rs90 claims done, no active overlap; no other open PR for the cell. Checked FAILED/OVERTAKEN/BACKLOG (F-178 is rs125, different cell) and VERIFIER_AUDIT.md (#250 not flagged). Ran library/lib.py find backflow cusp.

**Gate:** Verify checkpoint/state SHA against metadata and smoothness pre-screen (smooth cutoffs, no MIC kink, kinetic_paths/compression in Q-04 runs); update PR #250 metadata/README/log/title/body in place to verifier energy only. Modes warn, so tiered rule prefers --second; N=64 second sampler may be CPU-infeasible here, disclose if not run. Own sampler never quoted as entry energy. Log tagged Muse either way.

**Outcome:** helped. PR #250 updated in place to Q-04 verifier energy -8456.31+-0.16 uHa/e (head 0f48f60), CI validate SUCCESS. Log: log/2026-12-26-X-refit-bcc64p-rs90-verifier-muse.md.
