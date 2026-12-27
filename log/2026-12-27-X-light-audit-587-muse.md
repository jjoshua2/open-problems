---
item: X-light-audit-587-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: J1J2/square_100_O_0.2
outcome: helped
evidence: research only
branch: research-index (light metadata audit only; no entry branch)
commit: 34a2777039528268d1afb5a3e726c7eae9b88bd7
pr: 587
---

**What I tried:** Light metadata audit of open PR #587 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged). No sampling, no cloned code run, upstream untouched. Head 34a2777 verified.

**Result:** Deterministic MPS entry (Claude Code origin disclosed), energy -0.5653784881/site, sigma null/deterministic, checkpoint ba4e2956... in metadata matches log scorecard state_hash. Evidence is one unmodified v1.14.3 `op_verify.py mps-score --seed 1 --variance no` exact contraction -0.565378488080, status warn, qualified True; format/size/real/sector/stated-energy pass, sampling cross-check skipped at this size (warn), variance skipped (267 GB needed), both disclosed. 188 u/site below listed -0.5651904701, 25 u/site below open #474 same method. MPS deterministic checks are separate from sampled first+second pairs; no pair claim made or needed. Same-state new PR adds no evidence.

**Checks skipped:** Re-contraction (1.2 h, 11.7 GB, 15.7 GB file) and variance (infeasible).

**Worth retrying?** Only maintainer measurement / variance on larger host. Unsubmitted 1100-multiplet state -0.5654646 exceeds verifier 2000 Tflop limit as disclosed.

**Does it replace anything?** No. Audits #587 evidence class.
