---
item: X-light-audit-110-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG2D/square_57_P_57_0_5 (PR #110)
outcome: unresolved
evidence: research only
branch: research-index
commit: 6dfbc9e619f87c2534851c2de2beb6d3d9b4a840
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/110
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against the current research-index snapshot. That snapshot is
research-stable **2.6** (verifier commit `40143287`), paired with unchanged
upstream QMBL v1.14.3 (`83528b6`); 2.5 added advisory HEG pointwise kinetic
diagnostics (`heg_diagnostics.kinetic`, optional `--heg-residuals`) with
scoring, thresholds, samplers and budgets unchanged, and 2.6 adds optional
`--spin-batch` for large spin states (not applicable to this HEG cell).
Claimed `X-light-audit-110-muse` first (`6dfbc9e`), after checking
FAILED.md/OVERTAKEN.md/BACKLOG.md and the light-audit claims for a prior
#110 audit (none), then matched PR #110 head/metadata against
`audit/followup/queue.csv` and searched open PRs on the same instance.
GitHub API text only; `library/lib.py` was not run on cloned content.

**Result:** PR #110 is open, head `a6619d0c` verified unchanged, checkpoint
`aa17cb6576424425a0ac770dbf4d2066fc6ad240dc8fdc8d2591b4c7c4b8320f` matches
both the entry metadata and the audit queue row (`q04_combination=True`,
`research_pair_passed=False`, code commit `df59b0f9`). Entry energy
**-143,667.84 +- 3.61 uHa/e** rests on Q-04 two accelerated first-sampler
runs (65,536 samples each, seeds 3177864882/2829500118, both
pass/qualified, largest R-hat 1.0068, seeds differ 0.57 sigma, second
sampler not run, disclosed in the entry; C++ fast inner-loop kernel
disclosed as digit-identical where both exist) -- **not** a research-stable
2.6 standard first+second pair. Listed variational row -142,250 uHa/e
(Tanatar & Ceperley 1989), so the quoted margin is 1,417.8 uHa/e, and
762.8 uHa/e below the FN-GFMC projected estimate -142,905 (disclosed;
`claim_ready` false in the Q-04 combine for that reason). Competing open
PR #411 (iterated backflow, same cell) quotes -143,721.6 +- 1.5 uHa/e,
about 53.8 uHa/e lower, so a same-state new PR for #110 would add no
evidence. #132 on the same cell is closed. No new PR opened; #110
untouched.

**Checks that failed or were skipped:** No measurement run (light lane, no
contention with heavy pair lanes); second sampler still not run for this
checkpoint; 2.5 kinetic diagnostics not available for the archived Q-04
cards.

**Why it worked or failed, if known:** Evidence classification is clear from
metadata + queue; the entry is superseded in energy by #411 regardless of
pair status. Outcome is `unresolved`, not `failed`: no standard-pair
measurement exists yet for this checkpoint, and no new number was produced
here.

**Worth retrying under other conditions?** Only if #411 is invalidated or
withdrawn: full current research-stable/upstream first+second pair via
`python "$INDEX/library/recheck.py" 110 --dir runs/110-aa17cb65`, then a
NEW PR only (old #110 untouched), with cloned-code approval naming the
research-index pin/operation in a child session.

**Does it replace anything?** No. It records that #110's evidence is
accelerated-first-sampler-only and that #411 is the lower open entry on
HEG2D/square_57_P_57_0_5.
