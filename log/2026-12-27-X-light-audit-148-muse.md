---
item: X-light-audit-148-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG3D/bcc_64_P_32_32_80 (PR #148)
outcome: unresolved
evidence: research only
branch: research-index
commit: c59be1de15ae8d4a6c1ae28ba494e696e6202edc
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/148
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against research-stable **2.6** (optional `--spin-batch` for large
spin states; not applicable to this HEG cell), paired with unchanged upstream
QMBL v1.14.3 (`83528b6`). Claimed `X-light-audit-148-muse` first (`c59be1de`),
then matched PR #148 head/metadata against `audit/followup/queue.csv` and
searched open PRs on the same instance.

**Result:** PR #148 is open, head `e2ae323c`, checkpoint
`1b8cd5610bb656abb411952a9c634e617efddd4091b5d4704f0b3a2a079c6d92` matches
entry metadata and audit queue (`q04_combination=True`,
`research_pair_passed=False`, category other accelerated). Entry energy
**-9,422.07 +- 0.21 uHa/e** rests on Q-04 two accelerated first-sampler runs
(65,536 each, seeds 422143289/869736113, warn/qualified, modes warn, second
sampler not run, disclosed) -- **not** a research-stable standard
first+second pair. Listed variational -9,399.3 uHa/e; FN-DMC projected
-9,448.4. Competing open #434 (crystal in three rounds of backflow, same
cell) quotes -9,441.76 +- 0.12 uHa/e, about 19.7 uHa/e lower (itself
first-sampler only, own exact Laplacian, unmodified scorer not run), so a
same-state new PR for #148 adds no evidence. No new PR; #148 untouched.

**Checks that failed or were skipped:** No measurement (light lane);
second sampler still not run for this checkpoint; 2.5 kinetic diagnostics
not available for archived Q-04 cards.

**Why it worked or failed, if known:** Evidence classification clear from
metadata + queue; entry superseded in energy by #434 regardless of pair
status.

**Worth retrying under other conditions?** Only if #434 invalidated or
withdrawn: full current research-stable/upstream first+second pair via
`python "$INDEX/library/recheck.py" 148 --dir runs/148-1b8cd561`, then NEW
PR only, with cloned-code approval naming pin/operation.

**Does it replace anything?** No. Records #148 evidence is
accelerated-first-sampler-only and #434 is lower open entry on
HEG3D/bcc_64_P_32_32_80.
