---
item: X-light-audit-536-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: Hchain/chain_4_O_R10_none
outcome: helped
evidence: our verifier runs
branch: research-index (light metadata audit only; no entry branch)
commit: 3fd765a36c0ac9c13e6bab5adec983de966450ee
pr: 536
---

**What I tried:** Light metadata audit of open PR #536 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged). Claimed X-light-audit-536-muse first on research-index (2f2137c); no prior light-audit claim for #536 found. No sampling, no cloned code run, upstream untouched. Head 3fd765a verified, mergeable, CI dispatch/validate/comment SUCCESS.

**Result:** Checkpoint 1b871b80... downloaded from pinned code commit 25a82d9 and SHA-256 verified against metadata.yaml (hash only; file not loaded). Entry -0.500002120 +/- 7.30e-07 Ha/atom rests on a full-budget upstream first+second pair (official verifier v1.14.3, 1,048,576 samples each, seeds 11/12, both pass/qualified, agreement 1.27 sigma, all physics gates pass incl. kinetic_paths/compression/antisymmetry) — standard-pair-grade evidence, not Q-04. Margin 4.42 uHa/atom below listed FermiNet -0.4999977(6). Supersedes #235 (same checkpoint, still open, untouched per new-PR rule); no other competing open entry. Same-state new PR adds no evidence; none opened.

**Checks that failed or were skipped:** No re-measurement (light audit); checkpoint hashed but not loaded or run.

**Why it worked or failed, if known:** Evidence class is already complete; a 2.6.2 re-run adds no new evidence class.

**Worth retrying under other conditions?** No; await maintainer measurement.

**Does it replace anything?** No. Audits #536; #235 superseded but left open untouched.
