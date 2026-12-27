---
item: X-light-audit-531-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: HEG3D/sc_54_P_27_27_0.5
outcome: unresolved
evidence: our verifier runs
branch: research-index (light metadata audit only; no entry branch)
commit: 8c26e5f1c319df7496f83237f4edd67716c686e7
pr: 531
---

**What I tried:** Light metadata audit of open PR #531 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged, both re-verified). Claimed X-light-audit-531-muse first on research-index (09c4f52); checked README, BACKLOG/FAILED/OVERTAKEN text and claim/log filenames (no #531 audit). No sampling, no cloned code run, upstream untouched. Head 8c26e5f verified unchanged, mergeable, CI validate/comment/dispatch SUCCESS.

**Result:** Checkpoint fe755842... downloaded from pinned code commit d8a766f and SHA-256 verified against metadata.yaml (hash only; file not loaded or run). Entry 3.22028013 +/- 0.00011846 Ha/e rests on one disclosed reduced-budget upstream verifier v1.14.3 score (8,192 samples, seed 1, warn/qualified, all 9 physics gates pass; rhat/ess/modes warn). Full 65,536-sample score, second seed, and score --second explicitly not run — not a standard first+second pair. Margin 945.9 uHa/e below listed variational 3.221226(2), z=7.98 on verifier error bar, beats_qmbl_bar True; verifier plausibility note requires a second measurement with another sampler/local-energy implementation, still outstanding. Own C++ 5-run combination 3.220650(66) and crowded-start checks 3.22043-3.22080 sit ~370 uHa/e above the verifier value (~2.7 combined sigma vs own C++), so the reduced-budget verifier number may be a low fluctuation; even the own-sampling value is ~576 uHa/e below listed, so the record margin itself is not in doubt, only the quoted energy. Sole open entry on the cell. Same-state new PR adds no evidence; none opened.

**Checks that failed or were skipped:** No re-measurement (light audit); checkpoint hashed but not loaded; second sampler remains not run despite verifier note.

**Why it worked or failed, if known:** Evidence is honest tiered-rule reduced upstream score, but standard-pair status and the verifier-requested second measurement are unresolved, and the verifier-vs-own offset needs a fuller run to settle the quoted energy.

**Worth retrying under other conditions?** Yes, comparatively cheap cell (54e/rs0.5): full 2.6.2 pair (--heg-workers 4 --chunk-size 4) + --upstream pair, NEW PR only, needs cloned-code approval naming pin/operation.

**Does it replace anything?** No. Audits #531 only.
