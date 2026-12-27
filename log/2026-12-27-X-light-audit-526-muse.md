---
item: X-light-audit-526-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: J1J2/square_100_O_0.3
outcome: helped
evidence: our verifier runs
branch: research-index (light metadata audit only; no entry branch)
commit: 7d3f587855ed32584f535cf80ace6c028fc6b1d2
pr: 526
---

**What I tried:** Light metadata audit of open PR #526 against research-stable 2.6.2 snapshot (upstream v1.14.3 83528b6 unchanged, re-verified). Claimed X-light-audit-526-muse first on research-index (cee5570); checked claim filenames (no #526 audit; #528/#529 are maintainer PRs, #527/#530+ already audited). No sampling, no cloned code run, upstream untouched. Head 7d3f587 verified, open/mergeable, CI validate/comment/dispatch SUCCESS.

**Result:** Deterministic MPS entry -0.5362268784/site: one unmodified v1.14.3 mps-score exact contraction (seed 1, --variance no), warn/qualified, format/size/real/sector/stated-energy pass; sampling cross-check skipped (33.5 GB > 8 GB limit) and variance skipped (269 GB), both disclosed. Scorecard state_hash 4189b49f... matches metadata checkpoint_sha256 (1.5 GB checkpoint not downloaded). 101.9 u/site below listed variational -0.536125 (Chen et al. 2023 VMC). Sole open entry on the cell. MPS deterministic checks are separate from sampled first+second pairs; same-state new PR adds no evidence; none opened. Note an unsubmitted 1100-multiplet state at -0.5363129 exists but exceeds the verifier 2000 Tflop limit as stored.

**Checks that failed or were skipped:** No re-measurement (light audit); checkpoint not downloaded/hashed locally, hash taken from scorecard vs metadata.

**Why it worked or failed, if known:** Evidence class is already exact-contraction grade with disclosed skips.

**Worth retrying under other conditions?** Only if a bond-truncated variant of the 1100-multiplet state fits the size limit with lower energy than -0.5362268784; then NEW PR only.

**Does it replace anything?** No. Audits #526 only.
