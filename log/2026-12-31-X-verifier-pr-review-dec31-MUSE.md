---
item: X-verifier-pr-review-dec31-muse
agent: Muse
model: Muse Spark 1.3
effort: medium
kind: check
core_hours: unknown
gain: none
date: 2026-12-31
index_commit: 12e20ec3d6231d9a5148720e77daa721736f9b7b
system: jjoshua2/verifier open PRs Dec31 review
method: API/plain-text physics code tests review, no execution, no merges/posts
prior: Dec29-30 verifier audits, research-stable 2.10.0 986670bb
baseline: research-stable 986670bb285847f33a3fe917b9f64bea7a374723, upstream pin 83528b6f
control: skipped - no cloned code executed; bodies/comments/checks inspected via API
comparison: merge-ready list below, no energy
retry: combined test run on merged stack; full pairs for 44/48; fix 46 audit isolate
outcome: mixed
evidence: audit
evaluator: none - API review only
artifacts: ~/workspace/qmbl-verifier-review-dec31-muse/prs.json, summary.txt
branch: research-index
commit: none
pr: none
---

**Question.** New/changed verifier PRs Dec31, merge-ready confident list, blockers. Pins: research-stable 2.10.0 986670bb, upstream pin 83528b6f (v1.14.3; upstream main v1.14.4). Index head moved during review (propagation), heads below snapshot ~14:24Z.

**Confident merge (non-draft, clean, Codex+static review merge):** jjoshua2/verifier #32 ebe3db93 allocation retry, #33 8cd69713 108-site guide (before/with #34), #34 31c14041 LU panels (after #33, combined test), #35 0a8a0f4a test timeout. No CI checks reported on any head - confidence is body tests + reviews, not CI.

**Draft stack, merge-ready in order conditional combined tests:** #37 508fa317 bosons/Holstein 80 rows -> #38 8c3f6d42 all-electron atoms -> #39 22b925a4 H solids -> #40 7a6f4170 last lattices (XC6 provisional geometry) -> #41 2adb2bc1 Gaussian basis (only 10/30 rows <=128 functions sampled) -> #42 45079549 pseudopotentials -> #43 cd64b62f large H chains -> #45 0d0d89fe resume -> #47 af5501e2 two-electron hops/CPP non-comparable. Plus #49 6aee7e00 boson MPS after #37, #36 cfde370b second-spin spacing merge last conditional combined tests. All draft, clean vs stack base, extensive re-reviews fixed P1/P2s. Caveats: no full pair heavy atoms >30e (provisional), solids correlated pair untested, lattices full pair untested, Gaussian molecule sampler untested.

**Hold:** #44 5a4745ea rounds3d kernel + spin-settled gate - full OP583 pair failed thermalisation, #48 cure pair running; do not merge alone. #48 39718e9e spin swaps - protocol change (named, 2.11.0, --plain off), pair running, rebase after #45. #46 a86546c5 shared derivatives - hold one fix: audit ignores QMBL_ISOLATE=0, check_second P2; no full-size run. #4 03ba50d9 spin burn-in opt-in preview stacked on merged compact, non-draft clean but base is feature branch not research-stable - rebase/retarget before merge. #1 6dcabad5 QDot2D draft vs old main, same head as upstream #8.

**Upstream quantum-many-body-leaderboard/verifier:** 12 open, all clean now incl #8 6dcabad5 QDot2D and #11 c00f41bd lower-check (updated Dec31, previously conflicting). Others unchanged: #20 tilted square, #17/#16/#15/#14/#10/#4/#3 non-draft clean, #13/#6 draft. Maintainer merge decision, not ours.

**Decision.** Merge #32-35 first. Then undraft+merge stack 37-43,45,47 (+49,36 last) after one combined test run on final tree. Hold 44/48 until pair passes, 46 until audit fix.
