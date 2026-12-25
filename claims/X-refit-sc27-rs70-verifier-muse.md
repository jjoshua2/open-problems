---
item: X-refit-sc27-rs70-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-25
branch: muse-heg3d-sc27-rs70-verifier-20261225
---

**Plan:** Smooth-cutoff refit of HEG3D/sc_27_P_27_0_70 (listed variational -10749.86 uHa/e, MP-NQS; FN-DMC projected -10749.0 disclosed). 30-param capped SJB (closed-shell 27 plane-wave determinant, bounded dressing, a_k>=0 pair Jastrow exact like-spin cusp 1/4, bounded backflow/Fourier shells, capped crowding 0.5*tanh(w/0.5)), every MIC pair function x (1-(r/Lc)^2)^2 cutoff vanishing with derivative at Lc (no bare exp(-r_MIC/W), no sc7/sc19 MIC-invalid form), seeded from Muse sc27 rs50 Polyak params as data only, SR refit own sampler for training only. **Submission energy only from official verifier** op_verify.py score + score --second (approved verifier main 83528b6 + PR10 4aaaf93 + PR8 088e4d2); no own-sampler energy in any entry. Grepped all 415 claim contents (not filenames): X-sc27-polarized-pair-motion (Hubbard, open) covers rs1,2,5,10 only; Muse sc27 rs30/rs50/rs90 done/failed; X-effort-trial covers rect36 rs5 + bcc27 rs2, not this cell; Claude broad claims (polarized-large-2d, rounds-liquid-37, refit-3d-cubes, sc54, triangular) do not cover sc27 rs70. BACKLOG/FAILED/OVERTAKEN/UNTRIED/library INDEX text-searched, no sc27 rs70 entry; library/lib.py not run (cloned-content execution-risk), INDEX replicated. No open upstream PR for the cell (gh search).

**Success:** verifier score+second qualified, pooled >3 combined SE below listed, gates pass, submit own PR CI pass quoting verifier energy. **Inconclusive:** measured inside bars/below gate/unqualified. **Failed:** resolved above listed. **Unresolved:** blocked/no usable number.

**Outcome:** failed (Muse / Muse Spark 1.3). Official verifier reduced 8192-sample score -10690.04 +- 2.74 uHa/e, 59.8 above listed -10749.86, all physics gates pass, rhat fail at reduced budget. No second run, no PR. Log: log/2026-12-25-X-refit-sc27-rs70-verifier-muse.md
