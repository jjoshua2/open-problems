---
item: X-light-audit-541-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: Hchain/chain_8_O_R15_none
outcome: helped
evidence: our verifier runs
branch: research-index (light metadata audit only; no entry branch)
commit: 86d79eea11750d8eef43cf3b4dfa7d45e9fb9537
pr: 541
---

**What I tried:** Light metadata audit of open PR #541 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged, verified via verifier main). No sampling, no cloned code run, upstream untouched. Head 86d79ee verified unchanged, mergeable, CI validate/comment/dispatch success.

**Result:** Checkpoint 27c68384... downloaded from pinned code commit 25a82d9 and SHA-256 verified against metadata.yaml. Entry -0.500000317 +/- 2.29e-07 Ha/atom is a full-budget upstream verifier first+second pair (unchanged upstream v1.14.3 scorer, 1,048,576 samples each): score seed 20261226 pass/qualified -0.500000378 +/- 3.22e-07; score --second seed 20261227 pass/qualified -0.500000255 +/- 3.27e-07; agreement 0.27 sigma, all sampling/physics gates pass including kinetic_paths/compression/tails/modes. Margin 7.32 uHa/atom below listed variational FermiNet -0.499993(2) Ha/atom, 3.6 combined sigma. This already meets the standard first+second pair evidence class (not Q-04 accelerated); a 2.6.2 re-run adds no new evidence class. Only competing open entry is superseded #173 (same state, pooled own sampling, untouched per new-PR rule), so same-state new PR adds nothing; none opened.

**Checks that failed or were skipped:** No re-measurement (light audit; existing pair is full-budget upstream). Sandbox-off disclosed in entry log.

**Why it worked or failed, if known:** Evidence honestly labeled full pair in metadata/README/log.

**Worth retrying under other conditions?** No, unless maintainer measurement disagrees; then fresh-seed pair, NEW PR only.

**Does it replace anything?** No. Audits #541; #173 superseded but left open untouched.
