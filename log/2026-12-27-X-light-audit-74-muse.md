---
item: X-light-audit-74-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG2D/square_58_P_29_29_30 (PR #74)
outcome: unresolved
evidence: research only
branch: research-index
commit: 4e53699d7f46a614ec58ec06d8def137f343805a
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/74
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against the current research-index snapshot. That snapshot is now
research-stable **2.6** (verifier commit `40143287`), paired with unchanged
upstream QMBL v1.14.3 (`83528b6`); 2.5 added advisory HEG pointwise kinetic
diagnostics (`heg_diagnostics.kinetic`, optional `--heg-residuals`) with
scoring, thresholds, samplers and budgets unchanged, and 2.6 adds optional
`--spin-batch` for large spin states (not applicable to this HEG cell).
Claimed `X-light-audit-74-muse` first (`4e53699`), then matched PR #74
head/metadata against `audit/followup/queue.csv` and searched open PRs on
the same instance.

**Result:** PR #74 is open, head `642c1d03` verified unchanged, checkpoint
`03934249421dc2f287f61b9933d05c1265e08e9d244864c57f8726231495ea58` matches
both the entry metadata and the audit queue row (`q04_combination=True`,
`research_pair_passed=False`). Entry energy **-31,842.20 +- 0.84 uHa/e**
rests on Q-04 two accelerated first-sampler runs (65,536 samples each,
seeds 2040719090/2924184761, both warn/qualified, tails/modes warn, second
sampler not run, disclosed in the entry) -- **not** a research-stable
standard first+second pair. Listed variational row -31,654.5 uHa/e, so the
quoted margin is 187.7 uHa/e. Competing open PR #310 (iterated backflow
with correlated pair motion, same cell) quotes -31,973.7 +- 0.2 uHa/e,
about 131.5 uHa/e lower, so a same-state new PR for #74 would add no
evidence. No new PR opened; #74 untouched.

**Checks that failed or were skipped:** No measurement run (light lane, no
contention with heavy pair lanes); second sampler still not run for this
checkpoint; 2.5 kinetic diagnostics not available for the archived Q-04
cards.

**Why it worked or failed, if known:** Evidence classification is clear from
metadata + queue; the entry is superseded in energy by #310 regardless of
pair status.

**Worth retrying under other conditions?** Only if #310 is invalidated or
withdrawn: full current research-stable/upstream first+second pair via
`python "$INDEX/library/recheck.py" 74 --dir runs/74-03934249`, then a NEW
PR only (old #74 untouched), with cloned-code approval naming the
research-index pin/operation in a child session.

**Does it replace anything?** No. It records that #74's evidence is
accelerated-first-sampler-only and that #310 is the lower open entry on
HEG2D/square_58_P_29_29_30.
