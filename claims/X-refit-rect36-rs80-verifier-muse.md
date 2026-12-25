---
item: X-refit-rect36-rs80-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-25
branch: muse-heg3d-rect36-rs80-verifier-20261225
---

**Plan:** Smooth-cutoff refit of HEG3D/rect-3x3x2_36_P_18_18_80 (listed variational -9456.20 uHa/e). Balanced 36e SJB: two 18e plane-wave determinants (rectangular 3:3:2 box), spin-resolved pair Jastrow exact cusps (like 1/4, unlike 1/2), bounded backflow/Fourier shells, capped crowding 0.5*tanh(w/0.5), every MIC pair function x smooth cutoff vanishing with derivative at Lc (no bare exp(-r_MIC/W)). SR refit own sampler training only. **Submission energy only from official verifier** op_verify.py score + score --second (approved verifier main 83528b6 + PR10 4aaaf93 + PR8 088e4d2); no own-sampler energy in any entry. Claim contents grepped: X-effort-trial covers rect36 rs5 only (leave that cell alone), X-heg-rect36-certified is lower bounds; no claim/PR for rs80. BACKLOG/FAILED/OVERTAKEN/UNTRIED/library INDEX text-searched; library/lib.py not run (cloned-content execution-risk), INDEX replicated.

**Success:** verifier score+second qualified, pooled >3 combined SE below listed, gates pass, submit own PR CI pass quoting verifier energy. **Inconclusive:** measured inside bars/below gate/unqualified. **Failed:** resolved above listed. **Unresolved:** blocked/no usable number.

**Outcome:** failed (Muse / Muse Spark 1.3). Official verifier reduced score -9337.53 +- 2.97 uHa/e, 118.7 above listed -9456.20, physics gates pass, rhat fail. No PR. Log: log/2026-12-25-X-refit-rect36-rs80-verifier-muse.md
