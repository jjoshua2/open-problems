---
item: X-light-audit-47-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG2D/square_37_P_37_0_20 (PR #47)
outcome: unresolved
evidence: research only
branch: research-index
commit: 03b494a7fbfd4cad7f9b3c30d8c1da6dec7ed260
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/47
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against current research-stable **2.6.2** snapshot
(verifier `9d3ac17`; 2.6.2 adds optional `--heg-workers` CPU parallelism for
research score/pair, omit for upstream), paired with unchanged upstream
QMBL v1.14.3 (`83528b6`). Claimed `X-light-audit-47-muse` first
(`03b494a`), then matched PR #47 head/metadata against
`audit/followup/queue.csv` and searched open PRs on the same instance.

**Result:** PR #47 is open, head `86f5f97` verified unchanged. Current
checkpoint `98b54d0859d5c5066ccd4ce428aceaae17b21bb3467d920fe2257b044f4fabeb`
(code `6be4486`) does **not** match the queue row checkpoint `187db5da...`
(code `0a59166`): queue marks #47 `q04-previous`, `superseded=True`,
`research_pair_passed=False`, i.e. the queue row is the replaced earlier
state, not the current entry. Current entry energy
**-46,350.88 +- 0.27 uHa/e** rests on a full-budget first+second pair
(65,536 each, seeds 734521/118966, agreement 0.64 sigma, first warn tails /
second pass, both qualified) **but with two disclosed accelerated
replacements**: own exact Laplacian (checked vs verifier to ~1e-13 Ha on
32 samples) and compiled log|psi| (checked to 2.3e-10 on 64 configs);
unmodified `score` not run. So it is **not** a research-stable 2.6.2
standard pair and not an upstream score, despite having both sampler
variants. Listed patunz variational -46,282.7 uHa/e; margin 68.2 uHa/e.
No competing open entry found on HEG2D/square_37_P_37_0_20 (#47 sole open
by instance search), so a same-state new PR would add no evidence now.
No new PR; #47 untouched.

**Checks that failed or were skipped:** No measurement (light lane);
unmodified upstream score/pair still not run for checkpoint `98b54d08`;
2.5 kinetic diagnostics / 2.6.2 workers not applicable to archived cards.

**Why it worked or failed, if known:** Evidence classification clear from
metadata + log.txt; queue row is stale relative to current checkpoint
(previous-input), which is exactly the hash-matching trap VERIFICATION.md
warns about.

**Worth retrying under other conditions?** Yes: full 2.6.2 research pair
(try `--heg-workers 4 --chunk-size 4`) plus `--upstream pair` for
checkpoint `98b54d08`, then NEW PR only, with cloned-code approval naming
pin/operation. 37-electron rs20 should be among the more feasible HEG
pairs on this VM.

**Does it replace anything?** No. Records #47 current state is
accelerated-pair-only (both variants, replaced Laplacian/log|psi|) and
sole open entry on its cell; queue checkpoint is the superseded previous
state.
