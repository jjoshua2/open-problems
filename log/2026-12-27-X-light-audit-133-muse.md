---
item: X-light-audit-133-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG2D/square_57_P_57_0_30 (PR #133)
outcome: unresolved
evidence: research only
branch: research-index
commit: ac5d8cade9e23c3cb8e63eaeff6fc4dd3943fdc0
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/133
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against the current research-index snapshot. That snapshot is
research-stable **2.6** (optional `--spin-batch` for large spin states, not
applicable to this HEG cell; 2.5 added advisory HEG pointwise kinetic
diagnostics with scoring/thresholds/samplers/budgets unchanged), paired
with unchanged upstream QMBL v1.14.3 (`83528b6`). Claimed
`X-light-audit-133-muse` first (`ac5d8ca`), then matched PR #133
head/metadata against `audit/followup/queue.csv` and searched open PRs on
the same instance.

**Result:** PR #133 is open, head `f21596c3` verified unchanged, checkpoint
`477f44fc08f4cb7737118d0dd0e04520b822592c6700dc533d0d5b57c2411eea` and code
commit `6e055dde` match both the entry metadata and the audit queue row
(`q04_combination=True`, `research_pair_passed=False`). Entry energy
**-31,918.13 +- 0.40 uHa/e** rests on Q-04 two accelerated first-sampler
runs (65,536 samples each, seeds 1570783322/3608495133, both
warn/qualified, largest R-hat 1.0120, modes warn in second seed, second
sampler not run, disclosed in the entry) -- **not** a research-stable 2.6
standard first+second pair. Listed variational row -31,825.0 uHa/e, so the
quoted margin is 93.1 uHa/e (5.1 below FN-GFMC projected -31,913,
disclosed). Competing open PR #409 (iterated backflow, same cell) quotes
-31,946.9 +- 0.1 uHa/e, about 28.8 uHa/e lower; #155 quotes -31,888.2.
A same-state new PR for #133 would add no evidence. No new PR opened;
#133 untouched.

**Checks that failed or were skipped:** No measurement run (light lane, no
contention with heavy pair lanes); second sampler still not run for this
checkpoint; 2.5 kinetic diagnostics not available for the archived Q-04
cards; 2.6 spin batching not applicable.

**Why it worked or failed, if known:** Evidence classification is clear from
metadata + queue; the entry is superseded in energy by #409 regardless of
pair status.

**Worth retrying under other conditions?** Only if #409 is invalidated or
withdrawn: full research-stable 2.6/upstream first+second pair via
`python "$INDEX/library/recheck.py" 133 --dir runs/133-477f44fc`, then a
NEW PR only (old #133 untouched), with cloned-code approval naming the
research-index pin/operation in a child session.

**Does it replace anything?** No. It records that #133's evidence is
accelerated-first-sampler-only and that #409 is the lower open entry on
HEG2D/square_57_P_57_0_30.
