---
item: X-light-audit-539-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: HEG2D/square_42_P_21_21_50
outcome: unresolved
evidence: our verifier runs
branch: research-index (light metadata audit only; no entry branch)
commit: 1a1d0b45a7907d64fd5e24f599f040ed3bb4b1c7
pr: 539
---

**What I tried:** Light metadata audit of open PR #539 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged, verified via VERIFICATION.md pin and verifier main). Claimed X-light-audit-539-muse first on research-index (fd9f958); no prior light-audit claim/log for #539 found. No sampling, no cloned code run, upstream untouched. Head 1a1d0b4 verified unchanged, mergeable, CI validate success.

**Result:** Checkpoint 4bfe16a5... downloaded from pinned code commit ceb592c and SHA-256 verified against metadata.yaml (hash only; file not loaded). Entry -19,786.63 +/- 0.37 uHa/e rests on two full-budget 65,536-sample runs of official verifier v1.14.2 `op_verify.py score` (Q-04, seeds 1316535008/1123803077, both warn/qualified, agreement 0.55 sigma, all physics gates pass including kinetic_paths/compression; R-hat and modes warn, tails pass). The follow-up resubmissions table classifies this evidence as **original-first-twice**: two first-sampler runs, second sampler not run (disclosed; margin 132.63 uHa/e below listed variational -19,654.0 +/- 3.0, far beyond 3 sigma, though modes warn). This is honest disclosed evidence but NOT a standard first+second pair; standard-pair status unresolved. It supersedes #20 (same checkpoint, still open, untouched per new-PR rule), but competing open #348 iterated backflow at -19,826.8 +/- 0.1 uHa/e is ~40 uHa/e lower, so #539 is not the cell leader and a same-state new PR adds no evidence; none opened.

**Checks that failed or were skipped:** No re-measurement (light audit); checkpoint hashed but not loaded or run.

**Why it worked or failed, if known:** Evidence honestly labeled in metadata/README/log; gap is evidence class only (first sampler twice, no second), not a physics or labeling problem.

**Worth retrying under other conditions?** Only for evidence completeness: a full 2.6.2 pair (`--heg-workers 4 --chunk-size 4` research) + `--upstream pair` for checkpoint 4bfe16a5, then NEW PR only. Lower priority than #348's own evidence gap since #348 leads the cell. Needs cloned-code approval naming pin/operation.

**Does it replace anything?** No. Audits #539; #20 superseded but left open untouched; #348 remains the lower open entry.
