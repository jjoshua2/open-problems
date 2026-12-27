---
item: X-light-audit-524-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: J1J2/square_100_O_0.5
outcome: helped
evidence: our verifier runs
branch: research-index (light metadata audit only; no entry branch)
commit: 3827d0bee7ca41c463032961aa58963e7608fcee
pr: 524
---

**What I tried:** Light metadata audit of open PR #524 against research-stable 2.6.2 snapshot (upstream v1.14.3 83528b6 unchanged, re-verified). Claimed X-light-audit-524-muse first on research-index (0538708); checked README, BACKLOG/FAILED/OVERTAKEN and claim contents/search (no #524 audit). No sampling, no cloned code run, upstream untouched. Head 3827d0b verified unchanged, open/mergeable, CI validate/comment/dispatch SUCCESS.

**Result:** Deterministic MPS entry -0.4862478939/site: one unmodified v1.14.3 mps-score exact contraction (seed 1, --variance no), warn/qualified, format/size/real/sector/stated-energy pass; sampling cross-check skipped (33.6 GB > 8 GB limit) and variance skipped (270 GB), both disclosed. Scorecard state_hash 493ad9cc... matches metadata checkpoint_sha256 (1.65 GB checkpoint not downloaded). 147.9 u/site below listed variational -0.4861000000 (Peng and Chan 2025 VMC). Sole open entry on the cell. MPS deterministic checks are separate from sampled first+second pairs; same-state new PR adds no evidence; none opened. Note an unsubmitted 1100-multiplet state at -0.4863243 exists but exceeds the verifier 2000 Tflop limit as stored; the submitted state is already a bond-sized, re-optimised descendant at 1954 Tflop.

**Checks that failed or were skipped:** No re-measurement (light audit); checkpoint not downloaded/hashed locally, hash taken from scorecard vs metadata.

**Why it worked or failed, if known:** Evidence class is already exact-contraction grade with disclosed skips.

**Worth retrying under other conditions?** Only if a better bond allocation under the size limit, or a raised verifier limit for the 1100-multiplet state, gives a lower qualified energy; then NEW PR only.

**Does it replace anything?** No. Audits #524 only.
