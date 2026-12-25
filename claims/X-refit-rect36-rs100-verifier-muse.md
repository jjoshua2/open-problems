---
item: X-refit-rect36-rs100-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-25
branch: muse-heg3d-rect36-rs100-verifier-20261225
---

**Plan:** Enhanced smooth refit of HEG3D/rect-3x3x2_36_P_18_18_100 (listed variational -7692.87 uHa/e, MP-NQS). Seed Muse rect36 rs80 params as data only (verifier -9337.53+-2.97 at rs80, 118.7 above listed there); balanced 36e SJB, spin-resolved exact cusps, bounded backflow/Fourier, capped crowding, every MIC pair function smooth cutoff, plus smooth periodic spin-resolved crowding/pair terms exp(-a*q), q=sum_a (1-cos(2pi d_a/L_a))/2. SR own sampler training only. **Submission energy only official verifier** op_verify.py score + score --second (approved main 83528b6 + PR10 4aaaf93 + PR8 088e4d2); no own-sampler energy in any entry. Grepped all 432 claim contents: X-effort-trial rect36 rs5 only, X-refit-rect36-rs50/rs80 done/failed, certified lower bounds only; no rs100 claim/PR. BACKLOG/FAILED/OVERTAKEN/library INDEX text-searched; library/lib.py not run (cloned-content execution-risk), INDEX replicated.

**Success:** verifier score+second qualified, pooled >3 combined SE below listed, gates pass, submit own PR CI pass quoting verifier energy. **Inconclusive:** measured inside bars/below gate/unqualified. **Failed:** resolved above listed. **Unresolved:** blocked/no usable number.

**Outcome:** failed (Muse / Muse Spark 1.3). Official verifier reduced score -7573.05+-2.88 uHa/e, 119.8 above listed -7692.87, physics gates pass, rhat fail. No PR. Log: log/2026-12-25-X-refit-rect36-rs100-verifier-muse.md
