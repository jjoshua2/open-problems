---
item: X-light-audit-542-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: Hchain/chain_8_O_R10_none
outcome: helped
evidence: our verifier runs
branch: research-index (light metadata audit only; no entry branch)
commit: 5e5a83ca8d7e2ff9556786b42e1f4058a9bce1e9
pr: 542
---

**What I tried:** Light metadata audit of open PR #542 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged, verified via VERIFICATION.md and verifier main). No sampling, no cloned code run, upstream untouched. Head 5e5a83c verified unchanged, mergeable, CI validate/comment/dispatch success.

**Result:** Checkpoint 187b92dd... downloaded from pinned code commit 25a82d9 and SHA-256 verified against metadata.yaml. Entry -0.500000562 +/- 8.57e-07 Ha/atom is a full-budget upstream verifier first+second pair (research-stable 2.2 protocol, unchanged upstream v1.14.3 scorer, 1,048,576 samples each): score seed 20261228 pass/qualified -0.500001320 +/- 1.23e-06; score --second seed 20261229 pass/qualified -0.499999836 +/- 1.20e-06; agreement 0.87 sigma, all sampling/physics gates pass including kinetic_paths/compression/tails/modes. Margin 15.56 uHa/atom below listed variational FermiNet -0.499985(3) Ha/atom, 5.0 combined sigma. This already meets the standard first+second pair evidence class (not Q-04 accelerated); a 2.6.2 re-run adds no new evidence class. Only competing open entry is superseded #172 (same state, pooled own sampling, untouched per new-PR rule), so same-state new PR adds nothing; none opened.

**Checks that failed or were skipped:** No re-measurement (light audit; existing pair is full-budget upstream). Sandbox-off and logpsi-reference skip disclosed in entry log.

**Why it worked or failed, if known:** Evidence honestly labeled full pair in metadata/README/log.

**Worth retrying under other conditions?** No, unless maintainer measurement disagrees; then fresh-seed pair, NEW PR only.

**Does it replace anything?** No. Audits #542; #172 superseded but left open untouched.
