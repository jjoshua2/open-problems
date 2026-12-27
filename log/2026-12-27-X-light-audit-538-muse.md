---
item: X-light-audit-538-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: HEG2D/square_114_P_57_57_30
outcome: unresolved
evidence: our verifier runs
branch: research-index (light metadata audit only; no entry branch)
commit: 23b52d5629350072644d7c988a46b3ab0fcf2736
pr: 538
---

**What I tried:** Light metadata audit of open PR #538 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged, verified via VERIFICATION.md pin and verifier main). Claimed X-light-audit-538-muse first on research-index (bdf224a); no prior light-audit claim/log for #538 found in claims/ or log/ filenames, and BACKLOG/FAILED/OVERTAKEN searched for the cell. No sampling, no cloned code run, upstream untouched. Head 23b52d5 verified unchanged, mergeable, CI validate success.

**Result:** Checkpoint 33a26b5e... downloaded from pinned code commit fe1a073 and SHA-256 verified against metadata.yaml (hash only; file not loaded, deleted after hashing). Entry -31,894.84 +/- 0.41 uHa/e rests on two full-budget 65,536-sample Q-04 official verifier v1.14.3 runs (seeds 3551616726/2917626247, both warn/qualified, agreement 1.87 sigma, all physics gates pass including kinetic_paths/compression; R-hat warn 1.0336/1.0334, modes warn both seeds, tails pass). The follow-up resubmissions table classifies this evidence as **accelerated**: two first-sampler runs with a fast inner-loop kernel (verifier RNG/Coulomb/statistics/gates unchanged), second sampler not run (disclosed; margin 248.34 uHa/e below listed variational -31,646.5 +/- 4, far beyond 3 sigma, though R-hat/modes warn). This is honest disclosed evidence but NOT a standard first+second pair; standard-pair status unresolved. It supersedes #141 (same checkpoint, still open, untouched per new-PR rule); a lower pair-motion state (-31,959.83 +/- 0.17 uHa/e, one run, unfinished) exists in research with no PR yet, so finishing that state matters more than re-measuring this one. A same-state new PR adds no evidence; none opened.

**Checks that failed or were skipped:** No re-measurement (light audit); checkpoint hashed but not loaded or run.

**Why it worked or failed, if known:** Evidence honestly labeled in metadata/README/log; gap is evidence class only (accelerated first sampler twice, no second), not a physics or labeling problem.

**Worth retrying under other conditions?** Only for evidence completeness, and lower priority than finishing the lower pair-motion state: a full 2.6.2 pair (`--heg-workers 4 --chunk-size 4` research) + `--upstream pair` for checkpoint 33a26b5e on a larger host (114e pair heavy here), then NEW PR only. Needs cloned-code approval naming pin/operation.

**Does it replace anything?** No. Audits #538; #141 superseded but left open untouched; lower pair-motion state still unentered.
