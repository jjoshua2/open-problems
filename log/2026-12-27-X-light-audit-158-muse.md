---
item: X-light-audit-158-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG2D/square_114_P_57_57_50 (PR #158)
outcome: unresolved
evidence: research only
branch: research-index
commit: c08c3cea2c08607c2828bc3bcbb9528870d39da2
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/158
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against current research-stable **2.6.1** snapshot (verifier
`5f3a27e`), paired with unchanged upstream QMBL v1.14.3. Claimed
`X-light-audit-158-muse` first (`c08c3ce`), then matched PR #158
head/metadata against `audit/followup/queue.csv` and searched open PRs on
the same instance.

**Result:** PR #158 is open, head `9330702`, checkpoint
`c9b1cfeefedb6612c14ccc4b1c8b8ce021c762eed7faac7e59937c538156c0ad` matches
entry metadata and audit queue (`research_pair_passed=False`, category
original open / capped-flow, `sampled_heg=True`). Entry energy
**-19,772.36 +- 0.20 uHa/e** rests on own sampling only (two runs of
20,480 samples, 64 chains; metadata/README: "No full verifier run") --
**not** a research-stable standard first+second pair and not an upstream
verifier score. Listed variational -19,648.0 uHa/e (Tanatar-Ceperley).
No lower competing open entry found on HEG2D/square_114_P_57_57_50
(#158 sole open entry), so a same-state new PR would add no evidence.
No new PR; #158 untouched.

**Checks that failed or were skipped:** No measurement (light lane);
neither sampler of a standard pair has been run for this checkpoint
under the verifier; 2.5/2.6.1 kinetic/charge/spin diagnostics not
available for own-sampler runs.

**Why it worked or failed, if known:** Evidence classification clear from
metadata + queue; standard-pair evidence still missing for a sole entry.
114-electron cell makes a full pair heavy on this VM under contention.

**Worth retrying under other conditions?** Yes, when CPU allows or on a
larger host: full current research-stable/upstream first+second pair via
`python "$INDEX/library/recheck.py" 158 --dir runs/158-c9b1cfee`, then NEW
PR only, with cloned-code approval naming pin/operation.

**Does it replace anything?** No. Records #158 evidence is own-sampler-only
and it remains sole open entry on HEG2D/square_114_P_57_57_50.
