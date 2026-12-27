---
item: X-light-audit-521-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: Hubbard/rectangular-4x16_64_PO_32_2
outcome: unresolved
evidence: our verifier runs
branch: research-index (light metadata audit only; no entry branch)
commit: 656367630f354bb40bc601832857bb40a5569ad2
pr: 521
---

**What I tried:** Light metadata audit of open PR #521 against research-stable 2.6.2 snapshot (upstream v1.14.3 83528b6 unchanged, re-verified). Claimed X-light-audit-521-muse first on research-index (675a26b); checked README and claim/log contents (no #521 audit). No sampling, no cloned code run, upstream untouched. Head 6563676 verified unchanged, open/mergeable, CI validate/comment/dispatch SUCCESS. Checkpoint c809e3c1... streamed (342 MB) and SHA-256 verified against metadata (hash only, not loaded).

**Result:** Sampled DMRG MPS entry -1.1712795130+-0.0000076639/site, 201.4 u/site below listed DMRG -1.1710781, sole open entry on the cell. Evidence is two full-budget 131,072-sample score runs (seeds 401/402, both warn/qualified, Hill tail 2.54/2.55, agree 1.0 combined sigma), but both used verifier v1.14.3 plus the PR #4 burn-in fix and C++ amplitudes/local energies substituted for the submitted flax kernel (cross-checked to ~1e-13 per block, disclosed); unmodified verifier explicitly not run at full length, and no second sampler. So this is not a 2.6.2 standard first+second pair or an unmodified upstream score. Same-state new PR adds no evidence; none opened.

**Checks that failed or were skipped:** No re-measurement (light audit); checkpoint hashed only, not loaded or sampled.

**Why it worked or failed, if known:** Evidence class gap is the patched scorer + substituted inner loops and missing second sampler, not the energy: DMRG's own energy -1.171283 agrees with the sampled value.

**Worth retrying under other conditions?** Yes: full 2.6.2 pair + --upstream pair on a GPU/larger host (flax kernel ~0.9 s/local energy on one CPU core), then NEW PR only. Needs cloned-code approval naming pin/operation.

**Does it replace anything?** No. Audits #521 only.
