---
item: X-light-audit-137-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG2D/square_69_P_69_0_20 (PR #137)
outcome: unresolved
evidence: research only
branch: research-index
commit: f48aafdeea1bb09c335433eeaee0cce0a4c3ea9d
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/137
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against research-stable **2.6** (verifier `40143287`, upstream
QMBL v1.14.3 `83528b6` unchanged; 2.6 `--spin-batch` not applicable to this
HEG cell, 2.5 kinetic diagnostics advisory only). Claimed
`X-light-audit-137-muse` first (`f48aafd`), matched PR #137 head/metadata
against `audit/followup/queue.csv`, searched open PRs on the same instance.

**Result:** PR #137 open, head `064764e2`, checkpoint
`1149293da161b8e96b9b3c1e51ac681c85ed3102d7ed522655c4c6f8bcea5899` matches
metadata and queue (`q04_combination=True`, `research_pair_passed=False`).
Entry **-46,270.76 +- 0.52 uHa/e** rests on Q-04 two accelerated
first-sampler runs (65,536 each, seeds 1649853165/2380663855, both
pass/qualified, second sampler not run, disclosed) -- **not** a standard
first+second pair. Listed variational -46,085.0 uHa/e, margin 185.8.
Competing open #443 (iterated backflow, same cell) quotes
-46,301.06 +- 0.24 uHa/e, ~30.3 uHa/e lower, so a same-state new PR adds
no evidence. No new PR; #137 untouched.

**Checks that failed or were skipped:** No measurement run (light lane);
second sampler still not run for this checkpoint.

**Why it worked or failed, if known:** Classification clear from metadata +
queue; entry superseded in energy by #443 regardless of pair status.

**Worth retrying under other conditions?** Only if #443 invalidated/
withdrawn: full 2.6/upstream first+second pair via
`python "$INDEX/library/recheck.py" 137 --dir runs/137-1149293d`, then NEW
PR only, cloned-code approval naming pin/operation in a child session.

**Does it replace anything?** No. Records #137 evidence as
accelerated-first-sampler-only and #443 as lower open entry on
HEG2D/square_69_P_69_0_20.
