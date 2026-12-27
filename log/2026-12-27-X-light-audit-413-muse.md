---
item: X-light-audit-413-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: J1J2/square_256_P_0.52 (PR #413)
outcome: unresolved
evidence: research only
branch: research-index
commit: 28ddb9b
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/413
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against current research-stable **2.6.1** snapshot (2.6
`--spin-batch` relevant to this large spin state; 2.6.1 adds optional HEG
band residuals, not applicable here), paired with unchanged upstream QMBL
v1.14.3. Claimed `X-light-audit-413-muse` first (`28ddb9b`), avoiding
#115/#149 approved-pair lane, then matched PR #413 head/metadata against
`audit/followup/queue.csv` and searched open PRs on the same instance.
Note: #126 light audit was already claimed/done by another lane when checked.

**Result:** PR #413 is open, head `b16ad87`, checkpoint
`61f4997c811627a9e43b287973dd89f3426ec55bdc2dc66595545438a80937c4` matches
entry metadata and audit queue (`spin-short-burn`, `research_pair_passed=False`).
Entry energy **-0.492156 +- 0.000015 per site** rests on one full-budget
upstream v1.14.3 `score --second` run (65,536 samples, warn/qualified) on a
compiled copy of the state; **first sampler not run**, burn-in mostly skipped
(verifier issue 2), Hill tail 1.49 so sigma disclosed unreliable -- **not** a
research-stable standard first+second pair. Listed scidis value
-0.485817 +- 0.000027 per site. No competing open entry on
J1J2/square_256_P_0.52 (#413 sole open), so a same-state new PR would add no
evidence. No new PR; #413 untouched.

**Checks that failed or were skipped:** No measurement (light lane); first
sampler still not run for this checkpoint; compiled-vs-JAX state equivalence
only checked on test configurations per entry README.

**Why it worked or failed, if known:** Evidence classification clear from
metadata + queue; standard-pair evidence still missing for a sole entry, and
the quoted sigma is tail-unreliable.

**Worth retrying under other conditions?** Yes: full current
research-stable/upstream first+second pair via
`python "$INDEX/library/recheck.py" 413 --dir runs/413-61f4997c`
(try 2.6 `--spin-batch` for the 256-site spin state), then NEW PR only, with
cloned-code approval naming pin/operation. Heavy job; likely needs
uncontended CPU/GPU or maintainer measurement.

**Does it replace anything?** No. Records #413 evidence is
second-sampler-only with short burn-in and it remains sole open entry on
J1J2/square_256_P_0.52.
