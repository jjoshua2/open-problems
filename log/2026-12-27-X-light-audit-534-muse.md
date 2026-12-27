---
item: X-light-audit-534-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: HEG3D/sc_27_P_27_0_1
outcome: unresolved
evidence: our verifier runs
branch: research-index (light metadata audit only; no entry branch)
commit: 15427d9eb59a2810c373d46d3c72478031b2826f
pr: 534
---

**What I tried:** Light metadata audit of open PR #534 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged). Claimed X-light-audit-534-muse first on research-index (14948dd); no prior light-audit claim for #534 found. No sampling, no cloned code run, upstream untouched. Head 15427d9 verified unchanged, mergeable, CI dispatch/validate/comment SUCCESS.

**Result:** Checkpoint 0011a81d... downloaded from pinned code commit 5bb795e and SHA-256 verified against metadata.yaml (hash only; file not loaded or run). Entry 1.05172490 +/- 0.00003251 Ha/e rests on one disclosed reduced-budget upstream verifier v1.14.3 score (8,192 samples, seed 1, warn/qualified, all 9 physics gates pass; rhat/ess/thermalisation/tails/modes warn). Full 65,536-sample score, second seed, and score --second explicitly not run — not a standard first+second pair. Margin 46.1 uHa/e below listed variational 1.051771(4), z=1.41 on verifier error bar, beats_qmbl_bar False; verifier plausibility note requires a second measurement with another sampler/local-energy implementation (below a non-variational reference). Own C++ engine 100k samples gave 1.0517153 +/- 0.0000067 (provisional, own sampler). Sole open entry on the cell. Same-state new PR adds no evidence; none opened.

**Checks that failed or were skipped:** No re-measurement (light audit); checkpoint hashed but not loaded; second sampler remains not run despite verifier note.

**Why it worked or failed, if known:** Evidence is honest tiered-rule reduced upstream score, but standard-pair status and the verifier-requested second measurement are unresolved; margin is thin (1.41 sigma).

**Worth retrying under other conditions?** Yes, cheap-ish cell (27e/rs1): full 2.6.2 pair (--heg-workers 4 --chunk-size 4) + --upstream pair, NEW PR only, needs cloned-code approval naming pin/operation.

**Does it replace anything?** No. Audits #534 only.
