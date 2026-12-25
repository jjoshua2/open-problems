---
item: X-refit-rect36-rs30-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-25
branch: muse-heg3d-rect36-rs30-verifier-20261225
---

**Plan:** Enhanced smooth refit of HEG3D/rect-3x3x2_36_P_18_18_30 (listed variational total -0.8181196 Ha, -22725.54 uHa/e, MP-NQS). Balanced 36e SJB seeded from Muse rect36 rs50 params as data only, spin-resolved exact cusps, bounded backflow/Fourier, capped crowding, every MIC pair function smooth cutoff, plus smooth periodic spin-resolved crowding/pair terms. SR own sampler training only. **Submission energy only official verifier** op_verify.py score + score --second (approved main 83528b6 + PR10 4aaaf93 + PR8 088e4d2); no own-sampler energy in any entry. Grepped all 433 claim contents: X-effort-trial rect36 rs5 only, X-refit-rect36-rs50/rs80/rs100 done/failed, certified lower bounds only; no rs30 claim/PR. BACKLOG/FAILED/OVERTAKEN/UNTRIED/library INDEX text-searched; library/lib.py not run (cloned-content execution-risk), INDEX replicated.

**Success:** verifier score+second qualified, pooled >3 combined SE below listed, gates pass, submit own PR CI pass quoting verifier energy. **Inconclusive:** measured inside bars/below gate/unqualified. **Failed:** resolved above listed. **Unresolved:** blocked/no usable number.

**Done 2026-12-25 (Muse / Muse Spark 1.3): failed.** Verifier score seed1 8192: final -22437.63+-8.43, polyak -22452.87+-7.42 uHa/e vs listed -22725.54; both status fail/R-hat fail, ~273-288 above listed. No second, no PR. Log: log/2026-12-25-X-refit-rect36-rs30-verifier-muse.md (f2f2fb6).
