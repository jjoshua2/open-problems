---
item: X-light-audit-593-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: HEG3D/sc_14_P_7_7_30
outcome: unresolved
evidence: research only
branch: research-index (light metadata audit only; no entry branch)
commit: 607e0a4c75f4245c847de1743c42f27a1cc4e7f9
pr: 593
---

**What I tried:** Light metadata audit of open PR #593 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged). No sampling, no cloned code run, upstream untouched. Head 607e0a4 verified unchanged, mergeable.

**Result:** Checkpoint 0777049c... in metadata.yaml matches the pinned checkpoint URL at code commit 2eb75583. Entry energy -0.02297792 +/- 0.00000296 Ha/e rests on ONE reduced 49,152-sample unmodified upstream v1.14.3 alternate-sampler (--second) run, warn/qualified (log-amplitude R-hat 1.0158), all nine physics checks pass. That is not a 2.6.2 standard first+second pair: the earlier 8,192-sample first-sampler screen failed R-hat (1.0849) and was excluded, and a full research pair stopped for time without a score. Paired research comparisons estimate 3.81 +/- 0.21 uHa/e saving over #52 (merged 2026-12-26); that precision applies only to the paired difference. #593 is the sole open entry on this instance, so a same-state new PR adds no evidence; none opened.

**Checks that failed or were skipped:** Full first+second pair not run (light audit; authors' reduced run already took 9.42 core-hours on 4 cores, so a full pair is heavy here). 2.6.2 --heg-workers 4 --chunk-size 4 is the documented route for a fresh CPU pair on an expensive HEG state, same settings both samplers, research only; upstream submission check omits it.

**Why it worked or failed, if known:** Evidence is honestly labeled reduced single-sampler in metadata/README/log; classification unresolved only in the pair-evidence sense, not a negative result.

**Worth retrying under other conditions?** Yes: full 2.6.2 research pair + upstream pair for checkpoint 0777049c when CPU allows (or maintainer measurement, as the PR requests), then NEW PR only if it supersedes; needs cloned-code approval naming pin/operation in a child session.

**Does it replace anything?** No. Audits #593; #52 already merged.
