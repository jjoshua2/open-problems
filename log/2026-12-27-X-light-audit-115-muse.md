---
item: X-light-audit-115-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG2D/square_57_P_57_0_40 (PR #115)
outcome: unresolved
evidence: research only
branch: research-index
commit: b6cfec629c1c6d378342174e05e1d893c4420cb4
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/115
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against the current research-index snapshot: research-stable
**2.6** (verifier commit `40143287`, optional `--spin-batch` for large spin
states, not applicable to this HEG cell; 2.5 HEG kinetic diagnostics
advisory only), paired with unchanged upstream QMBL v1.14.3 (`83528b6`).
Claimed `X-light-audit-115-muse` first (`b6cfec6`), after checking
FAILED.md/OVERTAKEN.md/BACKLOG.md and prior light-audit claims for #115
(no hits), then matched PR #115 head/metadata against
`audit/followup/queue.csv`, `accelerated.csv` and `updates.csv`, and
searched open PRs on the same instance. GitHub API text only;
`library/lib.py` was not run on cloned content (INDEX regeneration not
needed for a claim/log-only change).

**Result:** PR #115 is open, head `89159755` verified unchanged, checkpoint
`4f27b7f284611340830d8b6dc778aab413d07c8308603f64fdae56b09efb213e` matches
entry metadata and audit queue (`q04_combination=True`,
`research_pair_passed=False`). Entry energy **-24,425.49 +- 0.29 uHa/e**
rests on Q-04 two accelerated first-sampler runs (65,536 each, seeds
2348977193/3798032450, both warn/qualified, agree 0.39 sigma, second
sampler not run) -- **not** a research-stable 2.6 standard first+second
pair, despite the PR body describing the runs as unmodified-verifier.
Listed variational row -24,360.0 +- 5.0 uHa/e (margin 65.5); 5.0 below
FN-GFMC projected -24,420.5, disclosed. Unlike recent light audits, no
lower competing open entry was found on this cell: the only other open
entry quoting it, #155 (neural backflow, nine instances), quotes
-24,381.00 +- 0.57 uHa/e, about 44.5 uHa/e higher. So a full standard
pair for this checkpoint would add real evidence. No new PR opened in
this light lane; #115 untouched.

**Checks that failed or were skipped:** No measurement run (light lane,
no contention with heavy pair lanes); second sampler still not run for
this checkpoint; 2.5 kinetic diagnostics not available for archived
Q-04 cards.

**Why it worked or failed, if known:** Evidence classification is clear
from metadata + audit follow-up tables. Outcome is `unresolved`, not
`failed`: no standard-pair measurement exists yet for this checkpoint
and no new number was produced here.

**Worth retrying under other conditions?** Yes -- this is a good pair
candidate since #115 appears to be the lowest open entry on the cell:
full current research-stable pair plus `--upstream pair` via
`python "$INDEX/library/recheck.py" 115 --dir runs/115-4f27b7f2`, then a
NEW PR only (old #115 untouched), with cloned-code approval naming the
research-index pin/operation in a child session.

**Does it replace anything?** No. It records that #115's evidence is
accelerated-first-sampler-only and that no lower open entry was found
on HEG2D/square_57_P_57_0_40.
