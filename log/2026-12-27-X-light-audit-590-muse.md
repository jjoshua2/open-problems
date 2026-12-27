---
item: X-light-audit-590-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: Hchain/chain_6_O_R10_none
outcome: helped
evidence: our verifier runs
branch: research-index (light metadata audit only; no entry branch)
commit: be870a5d1674ecdcac4bbd5af8058364d2aef339
pr: 590
---

**What I tried:** Light metadata audit of open PR #590 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged). No sampling, no cloned code run, upstream untouched. Head be870a5 verified unchanged, mergeable.

**Result:** Checkpoint 938b70af... in metadata.yaml matches the pinned checkpoint at code commit 25a82d9. Entry -0.499999764 +/- 8.869e-07 Ha/atom is a full-budget upstream verifier first+second pair (research-stable 2.4 protocol, unchanged upstream v1.14.3 scorer, 1,048,576 samples each): score seed 20261230 pass/qualified -0.499999238 +/- 1.199e-06; score --second seed 20261231 pass/qualified -0.500000400 +/- 1.318e-06; agreement 0.65 sigma, all sampling/physics gates pass including kinetic_paths/compression/tails/modes. Margin 8.76 uHa/atom below listed variational FermiNet -0.499991 Ha/atom. This already meets the standard first+second pair evidence class; a 2.6.2 re-run would add no new evidence class. Only competing open entry is superseded #174 (same state, pooled own sampling, untouched per new-PR rule), so same-state new PR adds nothing; none opened.

**Checks that failed or were skipped:** No re-measurement (light audit; existing pair is full-budget upstream). Sandbox-off disclosed in entry (VM unshare /proc unavailable, pinned own code).

**Why it worked or failed, if known:** Evidence honestly labeled full pair in metadata/README/log.

**Worth retrying under other conditions?** No, unless maintainer measurement disagrees; then fresh-seed pair, NEW PR only.

**Does it replace anything?** No. Audits #590; #174 superseded but left open untouched.
