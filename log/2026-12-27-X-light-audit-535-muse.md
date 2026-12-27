---
item: X-light-audit-535-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: HEG2D/square_69_P_69_0_40
outcome: unresolved
evidence: our verifier runs
branch: research-index (light metadata audit only; no entry branch)
commit: d3be44ca235d11e47bbf10ff005eeb075b6e5dd4
pr: 535
---

**What I tried:** Light metadata audit of open PR #535 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged). Claimed X-light-audit-535-muse first on research-index (fe94894); no prior light-audit claim for #535 found. No sampling, no cloned code run, upstream untouched. Head d3be44c verified, mergeable, CI dispatch/validate/comment SUCCESS.

**Result:** Checkpoint 86dc0b61... downloaded from pinned code commit 78cefc1 and SHA-256 verified against metadata.yaml (hash only; file not loaded); same checkpoint as superseded #151 (still open, untouched per new-PR rule), count once. Entry -24,432.33 +/- 0.22 uHa/e rests on two full-budget Q-04 accelerated first-sampler runs (65,536 each, warn/qualified, agreement 0.86 sigma, physics gates pass incl. kinetic_paths/compression/tails; rhat warn, modes warn first seed/pass second), second sampler not run (disclosed, margin 56.83 uHa/e below listed variational -24,375.5 +/- 2.0) — not a standard first+second pair. No other competing open entry. Same-state new PR adds no evidence; none opened.

**Checks that failed or were skipped:** No re-measurement (light audit); checkpoint hashed but not loaded or run; second sampler remains not run.

**Why it worked or failed, if known:** Evidence is honest tiered-rule/Q-04 accelerated first-twice, but standard-pair status is unresolved.

**Worth retrying under other conditions?** Only for completeness: full 2.6.2 pair (--heg-workers 4 --chunk-size 4) + --upstream pair on a larger host, NEW PR only, needs cloned-code approval naming pin/operation.

**Does it replace anything?** No. Audits #535; #151 superseded but left open untouched.
