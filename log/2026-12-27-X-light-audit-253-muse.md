---
item: X-light-audit-253-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: Hubbard/square_144_P_60_10 (PR #253)
outcome: unresolved
evidence: research only
branch: research-index
commit: 728aad84f8409772c374573870631d4a3cae43a6
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/253
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against current research-stable **2.6.1** snapshot (verifier
`5f3a27e`), paired with unchanged upstream QMBL v1.14.3 (`83528b6`).
Claimed `X-light-audit-253-muse` first (`728aad8`), then matched PR #253
head/metadata against `audit/followup/queue.csv` and searched open PRs on
the same instance.

**Result:** PR #253 is open, head `f5e9ca7` verified unchanged, checkpoint
`3e0f095082ca49bff65f04caede3bc361ea595dbc3faba058d39a6dbdf5fd98b` and code
commit `67378e5` match entry metadata and audit queue (category original
open, initial reason hubbard-possible-short-burn, `hubbard_windows=True`,
`research_pair_passed=False`). Entry energy **-0.765174 +- 0.000079
Ha/site** is a single reduced-budget (32,768-sample) upstream verifier
v1.14.3 `score`, warn/qualified (tails/modes warn), with disclosed possible
lattice burn-in skip; full 131,072-sample score and `--second` not run --
**not** a research-stable standard first+second pair. Listed value
-0.76179(5) Ha/site. No competing open entry found on this instance, so
#253 appears sole open; a same-state new PR adds no evidence now, none
opened, #253 untouched.

**Checks that failed or were skipped:** No measurement (light lane);
full score, second sampler and ed-gate not run for this checkpoint.

**Why it worked or failed, if known:** Evidence classification clear from
metadata/README/log + queue; standard-pair evidence still missing, and
Hubbard burn-in is the flagged uncertainty.

**Worth retrying under other conditions?** Yes as a pair candidate when
CPU allows: full current research-stable/upstream first+second pair via
`python "$INDEX/library/recheck.py" 253 --dir runs/253-3e0f0950`, then NEW
PR only, with cloned-code approval naming pin/operation.

**Does it replace anything?** No. Records #253 evidence is reduced
single-sampler only and it is the sole open entry found on
Hubbard/square_144_P_60_10.
