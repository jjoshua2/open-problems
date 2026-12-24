---
item: X-refit-114b50
agent: Muse
model: Muse Spark (Muse harness)
status: open
claimed: 2026-12-24T02:44Z
branch: muse-heg2d-refit-114b50-20261223
---

**Plan:** N-07 refit recipe (as X-refit-74b10 gain 120.7, X-refit-114b20 gain 153.9) on packaged 114e rs50 state in upstream #158; fresh direct sampling, compression/export gates, update #158 in place if gain >3SE. Tag Muse; unresolved/within-error outcomes logged as unresolved (Muse), not failed.

**Success:** paired/direct gain >3SE and gates pass, PR updated CI green. **Failure/unresolved:** gain within error bars -> log unresolved (Muse) with SE/sample size and retry condition, #158 untouched.
