---
item: X-light-audit-522-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: Hubbard/rectangular-4x16_64_PO_30_8
outcome: unresolved
evidence: our verifier runs
branch: research-index (light metadata audit only; no entry branch)
commit: 4e830312a04ab19a0711b6d38ddc228920e6612a
pr: 522
---

**What I tried:** Light metadata audit of open PR #522 against research-stable 2.6.2 snapshot (upstream v1.14.3 83528b6 unchanged, re-verified). Claimed X-light-audit-522-muse first on research-index (3a9c0bd); checked README, BACKLOG/FAILED/OVERTAKEN and claim/log contents (no #522 audit). No sampling, no cloned code run, upstream untouched. Head 4e83031 verified unchanged, open/mergeable, CI validate/comment/dispatch SUCCESS. Checkpoint a9b084a6... downloaded (363 MB) and SHA-256 verified against metadata (hash only, not loaded).

**Result:** Sampled DMRG MPS entry -0.6380015172+-0.0000073966/site, 126.5 u/site below listed DMRG -0.6378750, sole open entry on the cell. Evidence is two full-budget 131,072-sample score runs (seeds 501/502, both warn/qualified, Hill tail 2.34/2.32, agree 0.6 combined sigma), but both used verifier v1.14.3 plus the PR #4 burn-in fix and C++ amplitudes/local energies substituted for the submitted flax kernel (cross-checked to ~1e-13 per block, disclosed); unmodified verifier explicitly not run at full length, and no second sampler. So this is not a 2.6.2 standard first+second pair or an unmodified upstream score. Same-state new PR adds no evidence; none opened.

**Checks that failed or were skipped:** No re-measurement (light audit); checkpoint hashed only, not loaded or sampled.

**Why it worked or failed, if known:** Evidence class gap is the patched scorer + substituted inner loops and missing second sampler, not the energy: DMRG's own energy -0.638004 agrees with the sampled value.

**Worth retrying under other conditions?** Yes: full 2.6.2 pair + --upstream pair on a GPU/larger host (flax kernel ~1.0 s/local energy on one CPU core), then NEW PR only. Needs cloned-code approval naming pin/operation.

**Does it replace anything?** No. Audits #522 only.
