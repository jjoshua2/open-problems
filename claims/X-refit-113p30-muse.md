---
item: X-refit-113p30-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: released
claimed: 2026-12-24T11:50Z
branch: muse-refit-113p30-20261224
---

**Plan:** HEG2D/square_113_P_113_0_30, free per UNTRIED.md (listed -0.0318215 Ha/e, rival Yiannosste PR #155 at -0.03185196(53); no jjoshua2 PR/claim found live 2026-12-24). Capped three-electron SR/linear-method refit at target, starting from sibling 113e rs20 packaged params (PR #114, pinned ffe3b3b) used as data only; evaluator/sampler reimplemented by Muse from the state equations read as text. Library searched by INDEX text (lib.py not run: cloned content). rs40 untouched (claimed by another Muse lane).

**What would count as success, and as failure:** Success: fresh direct energy beats listed AND rival #155 by >2-3 combined SE, compression + crowded-start + export (no erf/asinh, .npz only) + parity gates pass; then submit own upstream PR disclosing own-sampling/no full verifier. Failure: measured energy not clearing rival/listed at gate (inconclusive if inside error bars, failed if resolved negative), or a gate fails; log either way, no PR.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative.

**If this retries something in FAILED.md or OVERTAKEN.md:** Earlier ladder transfer at 113/30 measured -43+-29 uHa/e margin (do-not-post that state); F-033 density-transfer shape warning and F-056 compression warning noted. Different this time: shapes/coefficients refitted at target with capped (c=0.5 tanh) three-electron term, crowded-start gate, sibling refits at 57/30 and 69/30 sit far below rival.
