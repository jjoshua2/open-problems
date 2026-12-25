---
item: X-refit-sc7-rs100-smooth-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-25
branch: muse-heg3d-sc7-rs100-smooth-20261225
---

**Plan:** Smooth-cutoff refit of HEG3D/sc_7_P_7_0_100 (listed variational -7746.55 uHa/e) after MIC audit invalidated PR #402 (correction ~+145, true ~47 above listed; best retry candidate). Capped crowding Gaussian x (1-t^2)^3 cutoff, all MIC functions vanishing derivative at boundary, seed from #402 params data only, SR refit own sampler for training only. **Submission energy only from official verifier** op_verify.py score + score --second (approved verifier main 83528b6 + PR10 4aaaf93 + PR8 088e4d2); no own-sampler energy in entry. Grepped claim contents: X-ring-shares-dense-3d covers sc7 rs1,2,5,10, explicitly not rs20-100; X-refit-sc7-rs100-muse done/invalid; MIC audit log names this retry. BACKLOG/FAILED/OVERTAKEN/library INDEX text-searched; library/lib.py not run (cloned-content execution-risk), INDEX replicated.

**Success:** verifier score+second qualified, pooled >3 combined SE below listed, gates pass, submit own PR CI pass. **Inconclusive:** inside bars/below gate/unqualified. **Failed:** resolved above listed. **Unresolved:** blocked.

**Outcome:** failed (Muse / Muse Spark 1.3). Smooth refit verifier -7716.23+-2.20 uHa/e (reduced 8192), 30.3 above listed, physics gates pass, rhat fail reduced. No submission. Log: log/2026-12-25-X-refit-sc7-rs100-smooth-muse.md
