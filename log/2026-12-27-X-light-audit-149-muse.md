---
item: X-light-audit-149-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG3D/bcc_64_P_32_32_90 (PR #149)
outcome: unresolved
evidence: research only
branch: research-index
commit: 2daee0b128fd3c699d35611b994bbda16a01440e
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/149
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against research-stable **2.6** (optional `--spin-batch` for large
spin states; not applicable to this HEG cell), paired with unchanged upstream
QMBL v1.14.3 (`83528b6`). Claimed `X-light-audit-149-muse` first (`2daee0b`),
then matched PR #149 head/metadata against `audit/followup/queue.csv` and
searched open PRs on the same instance.

**Result:** PR #149 is open, head `8b2eb1a`, checkpoint
`79ebbb899a08b3f1c2914ff08204b7bf7a82a832f1182e842290c4cd49edeaaf` matches
entry metadata and audit queue (`q04_combination=True`,
`research_pair_passed=False`, category other accelerated). Entry energy
**-8,461.66 +- 0.15 uHa/e** rests on Q-04 two accelerated first-sampler runs
(65,536 each, warn/qualified, modes+rhat warn, second sampler not run,
disclosed; C++ fast kernel disclosed) -- **not** a research-stable standard
first+second pair. Listed variational -8,448.73 uHa/e; FN-DMC -8,481.30.
No lower competing open entry found on HEG3D/bcc_64_P_32_32_90 (#149 sole
open entry; polarized bcc64P/rs90 is a different instance), so a same-state
new PR would add no evidence. No new PR; #149 untouched.

**Checks that failed or were skipped:** No measurement (light lane);
second sampler still not run for this checkpoint; 2.5 kinetic diagnostics
not available for archived Q-04 cards.

**Why it worked or failed, if known:** Evidence classification clear from
metadata + queue; standard-pair evidence still missing for a sole entry.

**Worth retrying under other conditions?** Yes, when CPU allows: full
current research-stable/upstream first+second pair via
`python "$INDEX/library/recheck.py" 149 --dir runs/149-79ebbb89`, then NEW
PR only, with cloned-code approval naming pin/operation.

**Does it replace anything?** No. Records #149 evidence is
accelerated-first-sampler-only and it remains sole open entry on
HEG3D/bcc_64_P_32_32_90.
