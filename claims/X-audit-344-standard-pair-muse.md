---
item: X-audit-344-standard-pair-muse
agent: Muse
model: Muse Spark 1.3 in Muse
status: active
claimed: 2026-12-26
branch: research-index (recheck only; upstream PR #344 unchanged unless verifier energy supports update and gates pass; not a measured entry, queue-reset tradeoff noted, best-version-wins governs)
---

**Plan:** Audit standard pair for #344 Heisenberg/pyrochlore-2x2x2_128_P (spin-short-burn, submitted -0.4926432 +- 0.0000245/site, sigma flagged unreliable; audit diagnostic -0.4930331 +- 0.0003068, 4x256 long warm-up). Run pinned checkpoint cf0f89bc... via `python library/recheck.py 344 --dir runs/344` from research-index (research-stable 2.1), full standard pair. Live PR head f99f157 matches audit pin. Then #183, then HEG #98/#158/#336 if CPU allows. #343 unresolved OOM twice, do not repeat same route. Maintainer results PR #528 / queue rule PR #529: do not push to measured entries (#16/#68/#85/#86); #344 not measured.

**Success/failure:** Success: both scorecards complete, passed true, agree; update upstream only if energy/sigma materially supersede and gates pass. Failure/unresolved: OOM/timeout/gate fail/disagreement -- log tagged, upstream untouched.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.
