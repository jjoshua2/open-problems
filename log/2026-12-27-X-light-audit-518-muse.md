---
item: X-light-audit-518-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: Hubbard/rectangular-4x16_64_PO_26_8
outcome: unresolved
evidence: our verifier runs
branch: research-index (light metadata audit only; no entry branch)
commit: b25de269b17672850a0a2f22ccd37805e4473f26
pr: 518
---

**What I tried:** Light metadata audit of open PR #518 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged, re-verified). Claimed X-light-audit-518-muse first on research-index (93bcb30); checked README, BACKLOG.md, FAILED.md, OVERTAKEN.md, and claim/log filenames (no #518 audit). No sampling, no cloned code run, upstream untouched. Head b25de26 verified unchanged, open/mergeable, CI validate/comment/dispatch SUCCESS. Checkpoint 45f78443... streamed (~243 MB) and SHA-256 verified against metadata (hash only, not loaded).

**Result:** Sampled DMRG MPS entry -0.8533682435+-0.0000199819/site, 368.2 u/site below listed DMRG -0.853000, sole open entry on the cell. Evidence is two full-budget 131,072-sample score runs (seeds 101/102, both warn/qualified, Hill tail 2.67/2.49, agree 1.1 combined sigma), but both used verifier v1.14.3 plus the PR #4 burn-in fix and C++ amplitudes/local energies substituted for the submitted flax kernel (cross-checked to ~4e-13, disclosed); unmodified verifier explicitly not run at full length, and no second sampler. So this is not a 2.6.2 standard first+second pair or an unmodified upstream score. Same-state new PR adds no evidence; none opened.

**Checks that failed or were skipped:** No re-measurement (light audit); checkpoint hashed only, not loaded or sampled.

**Why it worked or failed, if known:** Evidence class gap is the patched scorer + substituted inner loops and missing second sampler, not the energy: DMRG's own energy -0.853374 agrees with the sampled value.

**Worth retrying under other conditions?** Yes: full 2.6.2 pair + --upstream pair on a GPU/larger host (flax kernel ~1.0 s/local energy on one CPU core), then NEW PR only. Needs cloned-code approval naming pin/operation.

**Does it replace anything?** No. Audits #518 only.
