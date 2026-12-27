---
item: X-light-audit-523-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: J1J2/rectangular-8x16_128_PO_0.5
outcome: helped
evidence: our verifier runs
branch: research-index (light metadata audit only; no entry branch)
commit: 3a2d0112530d716ca65f2087e1cacfefba8b2a25
pr: 523
---

**What I tried:** Light metadata audit of open PR #523 against research-stable 2.6.2 snapshot (upstream v1.14.3 83528b6 unchanged, re-verified). Claimed X-light-audit-523-muse first on research-index (3171ef0); checked README, BACKLOG/FAILED/OVERTAKEN and claim/log filenames (no #523 audit). No sampling, no cloned code run, upstream untouched. Head 3a2d011 verified unchanged, open/mergeable, CI validate/comment/dispatch SUCCESS.

**Result:** Deterministic MPS entry -0.4955444435/site: one unmodified v1.14.3 mps-score exact contraction (seed 1, --variance no), warn/qualified, format/size/real/sector/stated-energy pass; sampling cross-check skipped (39.5 GB > 8 GB limit) and variance skipped (194 GB), both disclosed. Scorecard state_hash a2972fb9... matches metadata checkpoint_sha256 (2.1 GB checkpoint not downloaded). 8.62 u/site below listed variational -0.4955358281 (DMRG, Shrivastava and Basu 2026); listed extrapolation -0.495594(8) is lower but not a variational state. Sole open entry on the cell. MPS deterministic checks are separate from sampled first+second pairs; same-state new PR adds no evidence; none opened. Note an unsubmitted 1000-multiplet state at -0.4955529 exists but costs 3,060 Tflop to contract, above the verifier 2,000 Tflop limit; the submitted state is its bond-sized, re-optimised descendant at 1,940 Tflop.

**Checks that failed or were skipped:** No re-measurement (light audit); checkpoint not downloaded/hashed locally, hash taken from scorecard vs metadata.

**Why it worked or failed, if known:** Evidence class is already exact-contraction grade with disclosed skips.

**Worth retrying under other conditions?** Only if a better bond allocation under the size limit, or a raised verifier limit for the 1000-multiplet state, gives a lower qualified energy; then NEW PR only.

**Does it replace anything?** No. Audits #523 only.
