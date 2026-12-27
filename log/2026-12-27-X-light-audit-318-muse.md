---
item: X-light-audit-318-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: Hubbard/rectangular-16x32_512_P_224_8_t12_-0.2 (PR #318)
outcome: unresolved
evidence: research only
branch: research-index
commit: 84514ca6280e01da180ba2c32e3ac49fdbb0eeee
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/318
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against current research-stable **2.6.2** snapshot (verifier
`9d3ac17`; optional `--heg-workers` CPU parallelism for HEG research runs,
not applicable to this Hubbard cell), paired with unchanged upstream QMBL
v1.14.3 (`83528b6`). Claimed `X-light-audit-318-muse` first (`84514ca`),
then matched PR #318 head/metadata against `audit/followup/queue.csv` and
searched open PRs on the same instance.

**Result:** PR #318 is open, head `24b53c1`, checkpoint
`56cd1d84af0773bfbcd9d925fe06577e9e60b946db24b45ab2b7432afddbf90c` and code
commit `816537a` match entry metadata and audit queue (category original
open, initial reason hubbard-possible-short-burn, `hubbard_windows=True`,
`research_pair_passed=False`). Entry energy **-0.739288 +- 0.000075
Ha/site** is a single reduced-budget (16,384-sample) verifier `score` run,
qualified/warn -- **not** a standard first+second pair; full 131,072-sample
score and `--second` not run (authors estimate ~6.5 h on 4 cores for full
score). Listed variational -0.7371, listed fixed-node projected -0.7406
(entry is below variational, above projected). No lower competing open
entry found on this t'=-0.2 instance (#463 is the different no-t' instance).
A same-state new PR adds no evidence; none opened, #318 untouched.

**Checks that failed or were skipped:** No measurement (light lane);
second sampler and full-budget score still missing; possible short
Hubbard burn-in per audit queue.

**Why it worked or failed, if known:** Evidence classification clear from
metadata + queue; standard-pair evidence still missing.

**Worth retrying under other conditions?** Yes when CPU allows: full
current research-stable/upstream first+second pair via
`python "$INDEX/library/recheck.py" 318 --dir runs/318-56cd1d84`, then NEW
PR only, with cloned-code approval naming pin/operation.

**Does it replace anything?** No. Records #318 evidence is reduced
single-sampler only and it is the sole open entry on its instance.
