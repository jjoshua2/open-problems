---
item: X-light-audit-120-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG3D/sc_66_P_33_33_2 (PR #120)
outcome: unresolved
evidence: research only
branch: research-index
commit: e345670878e40fb1ae78cf994868ad080ac9bbcd
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/120
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against current research-stable **2.6.2** snapshot
(`jjoshua2/verifier 9d3ac17`, paired with unchanged upstream QMBL v1.14.3
`83528b6`). Claimed `X-light-audit-120-muse` first (`e345670`), then matched
PR #120 head/metadata against `audit/followup/queue.csv` and searched open
PRs on the same instance.

**Result:** PR #120 is open, head `a021eda`. **Checkpoint mismatch with the
queue:** current metadata checkpoint is
`f6150f81a3ed60382af0105336713bcd47c22af1090f4b8d075d61adb946dc89`
(code `4e2ae9a`), while the queue row records the previous, superseded state
`4fca5872...` (code `a379e410`, category other accelerated,
`q04_combination=True`, `research_pair_passed=False`). So
`recheck.py 120 --q04` targets the archived previous checkpoint, not the
live entry. Current entry energy **-3,473.49 +- 7.99 uHa/e** (131,072
samples) comes from two own runs through the verifier's `evaluate()` with
own CPU kernels in the inner loops (all-electron and one-electron moves,
agreeing 0.1 combined sigma; run 2 warm-up 300 sweeps vs verifier 2000;
kinetic check on 64 samples vs 256), disclosed "No official verifier run"
-- **not** a research-stable standard first+second pair and not an upstream
score. No variational value listed; listed projected FN-DMC -2,080 +- 40
uHa/e. Only competing open entry #219 (scidis) quotes +2,739.04 +- 55.54
uHa/e, ~6,213 uHa/e higher, so #120 is by far the lowest open entry and a
same-state new PR would add no evidence. No new PR; #120 untouched.

**Checks that failed or were skipped:** No measurement (light lane);
standard pair still not run for the live checkpoint `f6150f81`; queue row
does not describe the live state.

**Why it worked or failed, if known:** Evidence classification clear from
metadata/README; the Dec 25 in-place state replacement postdates the audit
queue snapshot.

**Worth retrying under other conditions?** Yes: full 2.6.2 research pair +
`--upstream pair` first+second for live checkpoint `f6150f81` (not the
queue's `--q04` archived state), then NEW PR only, with cloned-code
approval naming pin/operation. 66-electron rs2 pair is likely heavy here.

**Does it replace anything?** No. Records #120 live evidence is
own-evaluate-only, queue row is the superseded checkpoint, and #120 remains
lowest open entry on HEG3D/sc_66_P_33_33_2.
