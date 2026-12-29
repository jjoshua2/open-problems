---
item: X-verifier-prs-v1144-audit-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-29
index_commit: 368acfd549176a0ad0957bf17646b1db5831cd45
system: verifier PRs #3/#4/#6/#8/#10/#11/#13/#14/#15/#16/#17 vs v1.14.4
method: GitHub API mergeability/files/patch audit, no execution
prior: verifier PR #19 v1.14.4 d3af78f; open-problems #631 via verifier #14
baseline: verifier main d3af78f (v1.14.4), parent 83528b6 (v1.14.3)
control: v1.14.4 diff is only DESIGN.md section + op_verify.py VERSION/EXACT_RTOL/combine below-exact tolerance
comparison: 9/11 PRs MERGEABLE/CLEAN vs current main; #8 and #11 CONFLICTING/DIRTY
retry: recheck if maintainer PR #20 v1.14.5 merges first (touches DESIGN/op_verify/mps/score)
outcome: mixed
evidence: audit
evaluator: none; API only, no scorer run
artifacts: ~/workspace/qmbl-verifier-prs-v1144-muse/log-entry.md
branch: research-index
commit: none; audit only
pr: none
---

**Question and conditions.** Should jjoshua2 verifier PRs change after v1.14.4
(EXACT_RTOL=1e-9 relative tolerance in op_verify.py combine() below-exact
check, VERSION bump, DESIGN.md section; nothing else)? API only, no
execution, no pushes.

**Attempts in order.** Checks: PR list/heads, GraphQL mergeable/
mergeStateStatus vs current main d3af78f, changed files, patch keyword scan
(VERSION/EXACT_RTOL/combine/exact_record), #8/#11 op_verify+DESIGN patches,
open-problems #631 status/body, maintainer PR #20 files.

| PR | Head | vs v1.14.4 main | Touches op_verify/DESIGN | Recommendation |
|---|---|---|---|---|
| #3 impurity exact-MPS | 66161dc2 | MERGEABLE CLEAN | no (mps.py) | no change; combine tolerance applies automatically on merge, helps deterministic=exact |
| #4 NetKet burn-in | 2e8ae3d7 | MERGEABLE CLEAN | no | no change |
| #6 HEG redraw (draft) | b89bb205 | MERGEABLE CLEAN | yes, other regions | no change; no VERSION/combine edit |
| #8 QDot2D v1.15 | 088e4d2a | CONFLICTING DIRTY | yes | rebase/merge main: keep EXACT_RTOL+combine tolerance, VERSION stays v1.15, keep both DESIGN sections (same anchor), update body v1.14.3 refs; floor gate is proven bound 9-41% below, rtol irrelevant |
| #10 HEG burn-in spacing | 4aaaf934 | MERGEABLE CLEAN | DESIGN only, other region | no change |
| #11 lower-check | 1585c267 | CONFLICTING DIRTY | yes | rebase/merge main: DESIGN same-anchor section conflict; keep v1.14.4 section + lower-check section; lower-check is separate path, EXACT_RTOL does not apply; update body scorer-version wording |
| #13 molecular lower (draft) | 6dc50ad9 | MERGEABLE CLEAN | no | no change |
| #14 MPS symmetry blocks | 62837b4a | MERGEABLE CLEAN | DESIGN only | no code change; see #631 below |
| #15 --second zero-mean | 21f6b722 | MERGEABLE CLEAN | DESIGN only | no change; warn-only sampler check, unrelated |
| #16 sampler mobility | 147bce5f | MERGEABLE CLEAN | no | no change |
| #17 nonfinite rejection | 24b6bca7 | MERGEABLE CLEAN | no | no change |

**Decision.** Only #8 and #11 need a rebase/merge-main conflict fix, both
mechanical (DESIGN anchor; #8 also VERSION line). No PR needs a semantic
EXACT_RTOL change: the tolerance lives in combine(), inherited by every PR
when merged onto v1.14.4; sampled-energy PRs are unaffected beyond that.
No rebase needed for the nine clean PRs — GitHub merge brings v1.14.4 in;
rebasing them would only churn heads/review state.

#14/#631: #631 (open, clean, head a5c40576) is a variational MPS energy
-0.5054886596/site, above the true exact energy, no exact_record for
square_64_O_0.8, so EXACT_RTOL is irrelevant to it. #14 merges clean onto
v1.14.4; maintainer remeasure wording in #631 says unmodified v1.14.3
>=16 GB or #14 merged — still accurate, optionally comment that v1.14.4
supersedes v1.14.3 for remeasure. No push to #631 or #14 needed.

Watch: maintainer PR #20 v1.14.5 (tilted square, base d3af78f) touches
DESIGN/MPS_FORMAT/op_verify (VERSION only)/mps.py/score.py; if it merges
first, recheck #14 (mps.py/DESIGN), #8, #11, #3/#17 (score/mps regions)
for new conflicts before rebasing anything.
