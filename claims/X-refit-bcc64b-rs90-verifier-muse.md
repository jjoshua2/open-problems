---
item: X-refit-bcc64b-rs90-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: active
claimed: 2026-12-25
branch: muse-heg3d-refit-bcc64b-rs90-verifier-20261225
---

**Plan:** HEG3D/bcc_64_P_32_32_90 balanced rs90, PR #149 current Muse refit -8462.01 own sampling, listed -8448.73. Extended refit (84-param capped crowding/site-collective form as rs125 #359, smooth periodic terms only) seeded from #149 params data, own sampler training only. **Submission energy only from official verifier** op_verify.py score + score --second (approved verifier main 83528b6 + PR10 4aaaf93 + PR8 088e4d2); no own-sampler energy in entry. Grepped claim contents/filenames: X-gas-crystals-3d released 2026-12-25 explicitly freeing 64e rs90, X-refit-bcc64b-rs90-muse done, Q-04-bcc64-rs90 done; BACKLOG/FAILED/OVERTAKEN/library INDEX text-searched (library/lib.py not run, cloned-content execution-risk; INDEX replicated).

**Success:** verifier score+second qualified, pooled below #149 claim and listed >3 combined SE, gates pass, update #149 CI pass quoting verifier energy. **Inconclusive:** measured inside bars/below gate/unqualified. **Failed:** resolved above. **Unresolved:** blocked/no usable number.
