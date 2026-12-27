---
item: X-light-audit-519-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: Hubbard/rectangular-4x16_64_PO_28_2
outcome: unresolved
evidence: our verifier runs
branch: research-index (light metadata audit only; no entry branch)
commit: d2aabb87848f5840371a0d1d69bc17c4776626b1
pr: 519
---

**What I tried:** Light metadata audit of open PR #519 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged, re-verified). Claimed X-light-audit-519-muse first on research-index (ae63936); checked README, BACKLOG.md, FAILED.md, OVERTAKEN.md, and claim/log filenames (no #519 audit). No sampling, no cloned code run, upstream untouched. Head d2aabb8 verified unchanged, open/mergeable, CI validate/comment/dispatch SUCCESS. Checkpoint 78dab887... streamed (~222 MB) and SHA-256 verified against metadata (hash only, not loaded).

**Result:** Sampled DMRG MPS entry -1.2614625556+-0.0000142336/site, 275.1 u/site below listed DMRG -1.2611875, sole open entry on the cell. Evidence is two full-budget 131,072-sample score runs (seeds 201/202, both warn/qualified, Hill tail 2.52/2.66, agree 1.3 combined sigma), but both used verifier v1.14.3 plus the PR #4 burn-in fix and C++ amplitudes/local energies substituted for the submitted flax kernel (cross-checked to ~5e-13, disclosed); unmodified verifier explicitly not run at full length, and no second sampler. So this is not a 2.6.2 standard first+second pair or an unmodified upstream score. Same-state new PR adds no evidence; none opened.

**Checks that failed or were skipped:** No re-measurement (light audit); checkpoint hashed only, not loaded or sampled.

**Why it worked or failed, if known:** Evidence class gap is the patched scorer + substituted inner loops and missing second sampler, not the energy: DMRG's own energy -1.261458 agrees with the sampled value.

**Worth retrying under other conditions?** Yes: full 2.6.2 pair + --upstream pair on a GPU/larger host (flax kernel ~0.7 s/local energy on one CPU core), then NEW PR only. Needs cloned-code approval naming pin/operation.

**Does it replace anything?** No. Audits #519 only.
