---
item: X-refit-sc7-rs50-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-25
branch: muse-heg3d-refit-sc7-rs50-verifier-20261225
---

**Plan:** HEG3D/sc_7_P_7_0_50, listed variational -14660.89 uHa/e, exact target about -14661.8. Prior plain smooth SJB (X-refit-sc7-rs50-muse, done/failed) reached about -14601 own sampling. Enhanced smooth form: multi-determinant plane-wave excitation amplitudes (CI-like, symmetry-shell grouped) times capped smooth-cutoff SJB, seeded from prior params as data only, own sampler training only. **Submission energy only from official verifier** op_verify.py score + score --second (approved verifier main 83528b6 + PR10 4aaaf93 + PR8 088e4d2); no own-sampler energy in any entry. Grepped all 417 claim contents: X-sc7-3d-records released, X-refit-sc7-rs50-muse done, ring-shares covers rs1/2/5/10 only, no open claim/PR for rs50. BACKLOG/FAILED/OVERTAKEN/library INDEX text-searched (library/lib.py not run, cloned-content execution-risk; INDEX replicated).

**Success:** verifier score+second qualified, pooled below listed >3 combined SE, gates pass, submit PR CI pass quoting verifier energy. **Inconclusive:** measured inside bars/below gate/unqualified. **Failed:** resolved above listed. **Unresolved:** blocked/no usable verifier number.
