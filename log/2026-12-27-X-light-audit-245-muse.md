---
item: X-light-audit-245-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: Heisenberg/pyrochlore-2x2x6_96_P (PR #245)
outcome: unresolved
evidence: research only
branch: research-index
commit: ce11f3f6f181b5143fb9764b3c874fd30a0cb40e
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/245
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against research-stable **2.6.1** snapshot (verifier `5f3a27e`;
2.6.1 adds optional `--heg-residuals` bands, not applicable to this spin
cell; 2.6 `--spin-batch` is relevant to a retry), paired with unchanged
upstream QMBL v1.14.3 (`83528b6`). Claimed `X-light-audit-245-muse` first
(`ce11f3f`), then matched PR #245 head/metadata against
`audit/followup/queue.csv` and searched open PRs on the same instance.
Avoided #115/#149 approved pair lanes.

**Result:** PR #245 is open, head `fd42c52`, checkpoint
`c64aa34c89e91156937f3ee63843727e15149aadad0f718a6c213dc97207bded` matches
entry metadata and audit queue (`initial_reason=spin-short-burn`,
`spin_repeat=True`, `research_pair_passed=False`). Entry energy
**-0.497184 +- 0.000028 per site** rests on full-budget first+second
sampler runs (warn/qualified, agree 0.3 sigma) but with shortened spin
burn-in (16 of 4,096 sweeps, verifier issue 2, disclosed), Hill tail
index 1.53/1.76 (<2, sigma unreliable), and the sampled evaluator was a
compiled `fast.cpp` version, not the JAX state itself (agreement checked
on stored/walk configurations, disclosed) -- **not** a research-stable
2.6.1 standard first+second pair. Listed variational -0.4917(4).
No competing open entry found on Heisenberg/pyrochlore-2x2x6_96_P
(#245 sole open; other pyrochlore PRs are different instances), so a
same-state new PR would add no evidence now. No new PR; #245 untouched.

**Checks that failed or were skipped:** No measurement (light lane);
full-warmup pair still not run for this checkpoint; JAX state itself
still unscored.

**Why it worked or failed, if known:** Evidence classification clear from
metadata + queue; standard-pair evidence still missing for a sole entry,
and tail warnings make the quoted sigma unreliable.

**Worth retrying under other conditions?** Yes, good pair candidate when
CPU allows: full current research-stable/upstream first+second pair via
`python "$INDEX/library/recheck.py" 245 --dir runs/245-c64aa34c`
(consider 2.6 `--spin-batch`), then NEW PR only, with cloned-code
approval naming pin/operation.

**Does it replace anything?** No. Records #245 evidence is
shortened-burn-in compiled-evaluator first+second, sole open entry on
Heisenberg/pyrochlore-2x2x6_96_P.
