---
item: X-light-audit-537-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: HEG2D/square_113_P_113_0_20
outcome: unresolved
evidence: our verifier runs
branch: research-index (light metadata audit only; no entry branch)
commit: c56ea4a688eeb5b20d05621a5fc4cea0f95750b9
pr: 537
---

**What I tried:** Light metadata audit of open PR #537 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged, verified via verifier main). Claimed X-light-audit-537-muse first on research-index (8ad9664); no prior light-audit claim for #537 found. No sampling, no cloned code run, upstream untouched. Head c56ea4a verified, mergeable, CI dispatch/validate/comment SUCCESS.

**Result:** Checkpoint e55b13f6... downloaded from pinned code commit ffe3b3b and SHA-256 verified against metadata.yaml (hash only; file not loaded, deleted after hashing). Entry -46,224.54 +/- 0.32 uHa/e rests on two full-budget 65,536-sample Q-04 official verifier v1.14.3 runs (seeds 3519516332/2933514696, both warn/qualified, agreement 0.16 sigma, all physics gates pass including kinetic_paths/compression; R-hat pass, modes warn both seeds, tails pass/warn). VERIFICATION.md classifies #537 as quoting the accelerated runs from #114: count once, label **accelerated, first sampler twice** (fast inner-loop kernel, verifier RNG/Coulomb/statistics/gates unchanged), second sampler not run (disclosed; margin 194.54 uHa/e below listed variational -46,030 +/- 5, far beyond 3 sigma, though modes warn). Honest disclosed evidence but NOT a standard first+second pair; standard-pair status unresolved. Supersedes #114 (same checkpoint, still open, untouched per new-PR rule); no other competing open entry on the cell. A same-state new PR adds no evidence; none opened.

**Checks that failed or were skipped:** No re-measurement (light audit); checkpoint hashed but not loaded or run.

**Why it worked or failed, if known:** Evidence honestly labeled in metadata/README/log; gap is evidence class only (accelerated first sampler twice, no second), not a physics or labeling problem.

**Worth retrying under other conditions?** Only for evidence completeness: a full 2.6.2 pair (`--heg-workers 4 --chunk-size 4` research) + `--upstream pair` for checkpoint e55b13f6 on a larger host (113e pair heavy here), then NEW PR only. Needs cloned-code approval naming pin/operation.

**Does it replace anything?** No. Audits #537; #114 superseded but left open untouched.
