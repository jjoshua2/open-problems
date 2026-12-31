---
item: X-verifier-review-dec31pm-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-31
index_commit: 106d8548985423f9f2df7649d118cd945e32bd20
system: jjoshua2/verifier open PRs and upstream verifier open PRs
method: static/API code review, new/changed heads since 2026-12-31 ~09:26 EST review
outcome: helped
evidence: research only
---

# Verifier afternoon re-review Dec 31

Baseline morning: #32-35 confident; draft stack #37-43,45,47,49,36; hold #44,46,48,1,4; #51 mentioned.

## Counts
- jjoshua2/verifier open now: 13 (#1,4,32,33,34,35,44,46,48,49,50,51,52)
- New PRs since ~09:26 EST (14:26Z): 3 — #50 CI (14:31Z), #51 >128 orbitals (16:18Z), #52 HEG checkpoint/resume (16:24Z)
- Changed heads among previously-open: 2 — #46 third-review commit 221e72af 15:45Z, #49 wide-site/memory + merge research-stable 1cc995ed 16:47Z. (#51 also changed after opening, counted new.)
- Merged since morning: 10 — #36,37,38,39,40,41,42,43,45,47 (15:05-15:24Z). Research-stable now 21538b3b.
- Unchanged heads: #1 6dcabad5, #4 03ba50d9, #32 ebe3db93, #33 8cd69713, #34 31c14041, #35 0a8a0f4a, #44 5a4745ea, #48 39718e9e (last commits 14:22Z, before baseline; later updatedAt is comments).
- Upstream verifier open: 12 (#3,4,6,8,10,11,13,14,15,16,17,20), 0 new, 0 changed heads since morning (#8/#11 clean, updated earlier today).

## New/changed review
- #50 CI: merge-ready. Read-only permissions, pinned actions, persist-credentials false, rest group catches new test files, passed aggregate. All 11 groups + passed green on head f3e38b1e. Caveat: pull_request runs PR code with namespace sysctl — standard, no secrets; branch protection still manual. Draft only.
- #52 HEG checkpoint/resume: strong, non-draft, mergeable. Atomic fsync checkpoint, hash/seed/option refusal, re-evaluate walkers, hourly+burn-end+last-block, plain+compiled+both samplers, pair reuses finished half. Tests: 9 passed incl SIGKILL pair, plain tests, 2 after merge. Risks: no CI checks on head; hourly cadence loses up to 1h (block-boundary); env QMBL_HEG_SAVE_EVERY_S not in identity? verify; checkpoint contains walker positions (private file, same as lattice). Recommend merge after CI (#50) runs on it / one combined test.
- #51 >128 orbitals sampled excitations: draft, mergeable, head b10890a4 17:43Z still moving (4 reviews). Importance-sampled singles/doubles, exact in expectation, noise in error bar/variance, fresh draws per block (fixed config-tied bias factor-7), pilot occupations exact corrections, ~900 function cap. Be pair 0.9 sigma, heavy-tail warn. Risks: noisy near-exact (4 mHa Be), no CI on head, estimator variance/gates need full-size evidence. Hold draft.
- #46 shared derivatives changed: third review fixes overflow-into-agreement; body now claims isolate/QMBL_ISOLATE=0 plan naming, fallback on crash/hang/memory, audit vs plan. Earlier blocker apparently addressed. Still draft, no CI, no full-size run, atoms untested here. Near merge-ready pending CI/full-size.
- #49 boson MPS changed: wide-site tensor dedup + single memory budget refusing before allocation, merged current research-stable. 125 tests, 504-site pair exact vs TeNPy, second-code samples + floor. Still draft, no CI on head, sampled 504 pair running per body. Near merge-ready pending CI + that pair.

## Recommendation
Merge order: #50 first (enables CI), then #32-35 (unchanged confident, now test against new research-stable), #52, then #46/#49 after CI green. Hold #44/#48 (pair failed/cure), #51 draft moving, #1/#4 base issues unchanged.
No execution/merges/posts in this review.
