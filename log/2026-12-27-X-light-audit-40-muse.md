---
item: X-light-audit-40-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG2D/square_37_P_37_0_30 (PR #40)
outcome: unresolved
evidence: research only
branch: research-index
commit: f4f45710e6f65650b067657e03cdb9298ea3d9d2
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/40
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against current research-stable **2.6.2** snapshot (verifier
`9d3ac17`, paired with unchanged upstream QMBL v1.14.3 `83528b6`; 2.6.2 HEG
workers / 2.6.1 diagnostics not applicable to archived cards). Claimed
`X-light-audit-40-muse` first (`f4f4571`), then matched PR #40 head/metadata
against `audit/followup/queue.csv` and searched open PRs on the same instance.

**Result:** PR #40 is open, head `cc08087` verified unchanged. Queue row is
for the superseded earlier checkpoint `11a8c345...` (`superseded=True`,
`q04_combination=True`, `research_pair_passed=False`, group earlier capped);
the live entry carries a newer rounds-liquid state, checkpoint
`a12ddbea09c6d351fa92319f23fe3b8dcc9f62e142a5425f74e8f4cfe9cbce73`,
downloaded from the pinned code commit `6be4486` and SHA-256 verified against
metadata. Entry energy **-31,985.49 +- 0.15 uHa/e** rests on two full-budget
65,536-sample runs, first sampler pass/qualified and second sampler
warn/qualified (R-hat/tails), agreeing 0.95 sigma -- but with two disclosed
accelerated replacements (own exact Laplacian, checked vs verifier on 32
samples; compiled log|psi|, checked on 64 configurations) and the unmodified
`score` explicitly not run. That is accelerated first+second evidence, **not**
a research-stable 2.6.2 standard pair and not an upstream score. Listed
variational -31,909.5(3) uHa/e, so ~76.0 uHa/e below listed. No competing
open entry found on HEG2D/square_37_P_37_0_30 (#40 sole open), so a
same-state new PR would add no evidence. No new PR; #40 untouched.

**Checks that failed or were skipped:** No measurement (light lane);
unmodified scorer still not run for this checkpoint; queue reproduce command
targets the superseded `11a8c345` checkpoint, not the live `a12ddbea` state.

**Why it worked or failed, if known:** Evidence classification clear from
metadata/README/log + queue; standard-pair/upstream evidence still missing
for a sole entry, despite strong accelerated first+second agreement.

**Worth retrying under other conditions?** Yes, good pair candidate when CPU
allows: full 2.6.2 research pair + `--upstream pair` first+second for live
checkpoint `a12ddbea`, then NEW PR only, with cloned-code approval naming
pin/operation. Do not use the queue `--q04` command for the old checkpoint.

**Does it replace anything?** No. Records #40 live evidence is accelerated
first+second only, queue checkpoint superseded, sole open entry.
