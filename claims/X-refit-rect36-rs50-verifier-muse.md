---
item: X-refit-rect36-rs50-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-25
branch: muse-heg3d-rect36-rs50-verifier-20261225
---

**Plan:** Smooth-cutoff refit of HEG3D/rect-3x3x2_36_P_18_18_50 (listed variational total -0.5216283 Ha, -14489.68 uHa/e). Balanced 36e SJB seeded from Muse rect36 rs80 params as data only, spin-resolved exact cusps, bounded backflow/Fourier, capped crowding, every MIC pair function smooth cutoff. SR own sampler training only. **Submission energy only official verifier** op_verify.py score + score --second (approved main 83528b6 + PR10 4aaaf93 + PR8 088e4d2). Grepped claim contents: X-effort-trial rect36 rs5 only, X-refit-rect36-rs80 done/failed, certified lower bounds only; no rs50 claim/PR. BACKLOG/FAILED/OVERTAKEN/library INDEX text-searched; library/lib.py not run (cloned-content execution-risk), INDEX replicated.

**Outcome:** failed (Muse / Muse Spark 1.3). Official verifier reduced score -14286.93 +- 5.02 uHa/e, 202.8 above listed, rhat fail. No PR. Log: log/2026-12-25-X-refit-rect36-rs50-verifier-muse.md
