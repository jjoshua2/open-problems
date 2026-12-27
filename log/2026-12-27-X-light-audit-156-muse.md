---
item: X-light-audit-156-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG3D/bcc_64_P_32_32_100 (PR #156)
outcome: unresolved
evidence: research only
branch: research-index
commit: 936c7b7dfe2df72fda1e9416006cb65ac4e80fd4
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/156
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against research-stable **2.6.1** (verifier `5f3a27e`; optional
`--heg-residuals` bands diagnostics, sampling rules/gates unchanged), paired
with unchanged upstream QMBL v1.14.3 (`83528b6`). Claimed
`X-light-audit-156-muse` first (`936c7b7`), then matched PR #156
head/metadata against `audit/followup/queue.csv` and searched open PRs on
the same instance. Avoided approved #115/#149 pair lane.

**Result:** PR #156 is open, head `ccef97b`, checkpoint
`3e1ae6e8e7ec0bd1e589f3a357785f922a56edfd8798b3475e2bc77b8fdf8150` matches
entry metadata and audit queue (`q04_combination=False`,
`research_pair_passed=False`, group other accelerated; code commit
`a4dce1e`). Entry energy **-7,679.40 +- 0.69 uHa/e** is own direct MALA
sampling only (1,536 configs, seeds 403/404, disclosed "no full verifier
run was made for the refit weights") -- **not** a 2.6.1 standard
first+second pair, and not even a Q-04 accelerated combination for the
current checkpoint (the Q-04 card quoted in the body was for the previous
weights). Listed variational -7,671.29 +- 0.08 uHa/e; FN-DMC -7,697.4.
Competing open #458 (three-round backflow crystal, same instance) quotes
-7,696.38 +- 0.06 uHa/e, ~17.0 uHa/e lower, itself first-sampler only with
disclosed own-Laplacian/compiled-state replacements and no unmodified
`op_verify.py score`. A same-state new PR for #156 would add no evidence.
No new PR; #156 untouched.

**Checks that failed or were skipped:** No measurement (light lane);
neither sampler run by the unmodified verifier for this checkpoint;
2.5/2.6.1 kinetic/residual diagnostics not available for own-sampling
estimate.

**Why it worked or failed, if known:** Evidence classification clear from
metadata + queue; #156 is superseded in energy by #458, whose own
standard-pair evidence is also still missing.

**Worth retrying under other conditions?** Only if #458 is
invalidated/withdrawn: full current research-stable/upstream first+second
pair via `python "$INDEX/library/recheck.py" 156 --dir runs/156-3e1ae6e8`,
then NEW PR only, with cloned-code approval naming pin/operation.
Pair-verifying #458's lower state is the better target meanwhile.

**Does it replace anything?** No. Records #156 evidence is own-sampling-only
for the current checkpoint and it sits ~17 uHa/e above open #458 on
HEG3D/bcc_64_P_32_32_100.
