---
item: X-light-audit-464-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG2D/square_113_P_113_0_5 (PR #464)
outcome: unresolved
evidence: research only
branch: research-index
commit: a30958efef7c79bce9d48b9a75228df9efc4b032
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/464
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against research-stable **2.6** (2.6 adds optional `--spin-batch`
for large spin states; HEG scoring/samplers/budgets unchanged, 2.5 HEG
kinetic diagnostics advisory). Claimed `X-light-audit-464-muse` first
(`a30958e`), then matched PR #464 head/metadata/checkpoint against the audit
queue and searched open PRs on the same instance. This follows
X-light-audit-96-muse, which flagged pair-verifying #464's lower state
instead of #96.

**Result:** PR #464 is open, mergeable, CI validate/comment/dispatch
SUCCESS, head `780dc70d` verified unchanged. Checkpoint
`38b67101d2296bbb2bef272403c17777fbf649fdddf0a2866362f386da8640f0`
downloaded from the pinned code commit `3aa8373` and SHA-256 verified
against metadata. #464 has no row in `audit/followup/queue.csv` (not one of
the flagged checkpoints; #96 is, `q04_combination=True`,
`research_pair_passed=False`).

Entry energy **-143,743.64 +- 1.27 uHa/e** rests on a single full-budget
first-sampler run (128 chains, 65,536 samples, seed 101, warn/qualified,
Hill tail index 2.34 warn) in which two verifier parts were replaced for CPU
speed: local energy from the authors' own exact Laplacian (checked against
the verifier's on 8 samples, max diff 8.1e-13 Ha) and log|psi| inside the
sampler from a compiled copy of `state.py` (checked on 64 random
configurations, max diff 4.9e-12). No second sampler was run, and the
unmodified `op_verify.py score` was not run (only `logpsi-check` passed).
So this is **not** a research-stable standard first+second pair and not an
upstream verifier score; under the tiered rule it is own-sampler evidence
with disclosed replacements, however well cross-checked.

It is the lower of the two open entries on the cell: #96 quotes
-143,693.88 +- 5.78 uHa/e (own-sampler only), about 49.8 uHa/e higher;
listed variational -142,150.0 +- 50.0 uHa/e. No other open PR on
HEG2D/square_113_P_113_0_5. A same-state new PR now would add no evidence;
none opened, #464 untouched.

**Checks that failed or were skipped:** No measurement run (light lane).
The authors' accelerated run took 4,671 s wall on 4 CPU cores for one
sampler; an unmodified upstream first+second pair at 113 electrons/rs5 is a
heavy-lane job, likely infeasible under contention on this VM, and needs
cloned-code approval naming the research-index pin/operation in a child
session.

**Why it worked or failed, if known:** Evidence classification is clear
from metadata/README/log; the state is plausibly valid (exact-Laplacian and
compiled-state cross-checks in the log) but unconfirmed by any independent
sampler or unmodified scorer.

**Worth retrying under other conditions?** Yes, and it outranks #96: full
2.6 research pair + `--upstream pair` first+second for checkpoint
`38b67101`, then a NEW PR only (old #464 untouched) quoting the pair.
Priority rises further if maintainer measuring reaches this cell. If the
pair confirms near -143,744 uHa/e, #96's state is superseded in energy on
this cell.

**Does it replace anything?** No. It records that the cell's lowest open
entry rests on single-sampler, replaced-evaluator evidence and is the right
pair-verification target, ahead of #96.
