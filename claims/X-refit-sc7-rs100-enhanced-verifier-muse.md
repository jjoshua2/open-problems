---
item: X-refit-sc7-rs100-enhanced-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-25
branch: muse-heg3d-sc7-rs100-enhanced-20261225
---

**Plan:** Enhanced smooth refit of HEG3D/sc_7_P_7_0_100, listed variational -7746.55 uHa/e, no open PR. Prior smooth SJB verifier -7716.23+-2.20 (30.3 above listed, failed); retry condition was stronger form (site/crystal orbitals, pair-motion). This lane: smooth periodic cusp via r_eff=(L/pi)*sqrt(sum((1-cos(2pi d/L))/2)) (no bare exp(-r_MIC/W) kink), capped crowding with smooth periodic kernel, extra Fourier/crowding scales, trainable site-Gaussian determinant mixing, SR own sampler training only. Submission energy only from official verifier (approved main 83528b6 + PR10 4aaaf93 + PR8 088e4d2) score/second. Grepped all 422 claim contents: ring-shares sc7 rs1/2/5/10 only, prior sc7 rs100 claims done, no open overlap. FAILED F-175 (plane-wave expansion, no crowding/verifier), BACKLOG/OVERTAKEN/library INDEX text-searched; library/lib.py not run (cloned-content execution-risk), INDEX replicated.

**Gate:** verifier energy >3 SE below listed and gates pass -> submit own PR. Else log failed/inconclusive/unresolved tagged Muse, no PR.

**Outcome: failed (Muse, Muse Spark 1.3).** Verifier -7717.24+-2.26 uHa/e, 29.3 above listed; no PR. Log log/2026-12-25-X-refit-sc7-rs100-enhanced-verifier-muse.md.
