---
item: X-sc14-rs2-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T13:05Z
branch: muse-sc14-rs2-20261224
---

**Plan:** HEG3D/sc_14_P_7_7_2, free per UNTRIED.md (listed -0.0084275 Ha/e, rival OleSpjeldnas PR #205 at -0.008545(13); verified live 2026-12-24 no jjoshua2 PR and no live claim for rs=2; rs<=0.9 and rs>=3 siblings are other lanes, untouched). Own Slater-Jastrow-backflow + capped three-electron state written from equations, SR/linear-method refit at target from a generic cusp-correct start (no cloned code run; library/FAILED/OVERTAKEN searched by text, lib.py not run). Pivot from X-refit-113p30-muse, whose transport-map Laplacian blocked honest measurement in this lane.

**What would count as success, and as failure:** Success: fresh direct energy beats listed AND rival #205 by >2-3 combined SE, compression/crowded-start/export (no erf/asinh, .npz only)/parity gates pass; submit own upstream PR disclosing own-sampling/no full verifier. Failure: measured not clearing gate (inconclusive inside error bars, failed resolved negative) or gate fails; log either way, no PR.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative.

**If this retries something in FAILED.md or OVERTAKEN.md:** F-056/F-152 crowding: three-electron term capped per electron (c tanh(w/c)) and crowded-start gate required. No prior attempt at sc14 rs=2 found in FAILED/OVERTAKEN/log search.
