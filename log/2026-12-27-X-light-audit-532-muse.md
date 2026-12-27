---
item: X-light-audit-532-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: HEG3D/sc_54_P_27_27_1
outcome: unresolved
evidence: our verifier runs
branch: research-index (light metadata audit only; no entry branch)
commit: 030cd95c60f6b50a7905d687ce2ce3331d61b5a9
pr: 532
---

**What I tried:** Light metadata audit of open PR #532 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged, both re-verified). Claimed X-light-audit-532-muse first on research-index (b3a6c5b); checked README, BACKLOG/FAILED/OVERTAKEN text and claim contents (no #532 audit). No sampling, no cloned code run, upstream untouched. Head 030cd95 verified unchanged, mergeable, CI validate/comment/dispatch SUCCESS.

**Result:** Checkpoint ef0639b1... downloaded from pinned code commit d8a766f and SHA-256 verified against metadata.yaml (hash only; file not loaded or run). Entry 0.52950791 +/- 0.00006634 Ha/e rests on one disclosed reduced-budget upstream verifier v1.14.3 score (8,192 samples, seed 1, warn/qualified, all 9 physics gates pass; rhat/ess/thermalisation/modes warn). Full 65,536-sample score, second seed, and score --second explicitly not run — not a standard first+second pair. Margin 222.1 uHa/e below listed variational 0.529730(10), z=3.31 on verifier error bar, beats_qmbl_bar True; verifier plausibility note still requires a second measurement with another sampler/local-energy implementation (below a non-variational reference). Own C++ engine 9-run combination 0.529602(35) is provisional own sampling and ~94 uHa/e above the verifier value. Sole open entry on the cell. Same-state new PR adds no evidence; none opened.

**Checks that failed or were skipped:** No re-measurement (light audit); checkpoint hashed but not loaded; second sampler remains not run despite verifier note.

**Why it worked or failed, if known:** Evidence is honest tiered-rule reduced upstream score, but standard-pair status and the verifier-requested second measurement are unresolved.

**Worth retrying under other conditions?** Yes, comparatively cheap cell (54e/rs1): full 2.6.2 pair (--heg-workers 4 --chunk-size 4) + --upstream pair, NEW PR only, needs cloned-code approval naming pin/operation.

**Does it replace anything?** No. Audits #532 only.
