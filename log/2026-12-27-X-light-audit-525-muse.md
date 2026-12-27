---
item: X-light-audit-525-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: J1J2/square_100_O_0.4
outcome: helped
evidence: our verifier runs
branch: research-index (light metadata audit only; no entry branch)
commit: ed9152dfb781f1f8bcc9702b81d4675b5aaa2abb
pr: 525
---

**What I tried:** Light metadata audit of open PR #525 against research-stable 2.6.2 snapshot (upstream v1.14.3 83528b6 unchanged, re-verified). Claimed X-light-audit-525-muse first on research-index (1e48d1f); checked claim filenames (no #525 audit). No sampling, no cloned code run, upstream untouched. Head ed9152d verified, open/mergeable, CI validate/comment/dispatch SUCCESS.

**Result:** Deterministic MPS entry -0.5095049954/site: one unmodified v1.14.3 mps-score exact contraction (seed 1, --variance no), warn/qualified, format/size/real/sector/stated-energy pass; sampling cross-check skipped (33.5 GB > 8 GB limit) and variance skipped (270 GB), both disclosed. Scorecard state_hash 494f7341... matches metadata checkpoint_sha256 (1.6 GB checkpoint not downloaded). 187.5 u/site below listed variational -0.5093175 (Chen et al. 2023 VMC). Sole open entry on the cell. MPS deterministic checks are separate from sampled first+second pairs; same-state new PR adds no evidence; none opened. Note an unsubmitted 1100-multiplet state at -0.5095860 exists but exceeds the verifier 2000 Tflop limit as stored.

**Checks that failed or were skipped:** No re-measurement (light audit); checkpoint not downloaded/hashed locally, hash taken from scorecard vs metadata.

**Why it worked or failed, if known:** Evidence class is already exact-contraction grade with disclosed skips.

**Worth retrying under other conditions?** Only if a bond-truncated variant of the 1100-multiplet state fits the size limit with lower energy than -0.5095049954; then NEW PR only.

**Does it replace anything?** No. Audits #525 only.
