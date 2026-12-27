---
item: X-light-audit-520-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: Hubbard/rectangular-4x16_64_PO_30_2
outcome: unresolved
evidence: our verifier runs
branch: research-index (light metadata audit only; no entry branch)
commit: 6b8ecc516a3fa2772bbf30b67b23e36c151050a1
pr: 520
---

**What I tried:** Light metadata audit of open PR #520 against research-stable 2.6.2 snapshot (upstream v1.14.3 83528b6 unchanged, re-verified). Claimed X-light-audit-520-muse first on research-index (0acbf1f); checked README and claims (no #520 audit). No sampling, no cloned code run, upstream untouched. Head 6b8ecc5 verified unchanged, open/mergeable, CI validate/comment/dispatch SUCCESS. Checkpoint 0df486b9... streamed (340 MB) and SHA-256 verified against metadata (hash only, not loaded).

**Result:** Sampled DMRG MPS entry -1.2201876833+-0.0000127784/site, 281.5 u/site below listed DMRG -1.2199062, sole open entry on the cell. Evidence is two full-budget 131,072-sample score runs (seeds 301/302, both warn/qualified, Hill tail 2.41/2.51, seed 302 thermalisation warn, agree 0.7 combined sigma), but both used verifier v1.14.3 plus the PR #4 burn-in fix and C++ amplitudes/local energies substituted for the submitted flax kernel (cross-checked to ~1e-13, disclosed); unmodified verifier explicitly not run at full length, and no second sampler. So this is not a 2.6.2 standard first+second pair or an unmodified upstream score. Same-state new PR adds no evidence; none opened.

**Checks that failed or were skipped:** No re-measurement (light audit); checkpoint hashed only, not loaded or sampled.

**Why it worked or failed, if known:** Evidence class gap is the patched scorer + substituted inner loops and missing second sampler, not the energy: DMRG's own energy -1.220202 agrees with the sampled value.

**Worth retrying under other conditions?** Yes: full 2.6.2 pair + --upstream pair on a GPU/larger host (flax kernel ~0.7 s/local energy on one CPU core), then NEW PR only. Needs cloned-code approval naming pin/operation.

**Does it replace anything?** No. Audits #520 only.
