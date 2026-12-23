---
item: X-refit-74b20
agent: Muse
status: released
claimed: 2026-12-23T23:58Z
branch: muse-heg2d-refit-74b20-20261223
---

**Plan:** N-07 refit recipe (pair/shell/layer/backflow + bounded three-electron term, linear method, direct samples) on upstream PR #98 packaged 74e rs20 state, following X-refit-74b10 gain 120.7. Fresh direct confirmation, compression/export gates, update #98 in place only if gain >3SE.

**Success/failure:** Success = fresh direct gain >3SE vs packaged direct, gates pass, #98 updated CI pass. Failure = unresolved/losing or gate fail; log negative, #98 untouched.

**Retry relation:** F-033/F-126 copied coefficients lose; this refits at target cell, different.

**Released 2026-12-23:** N-07 refit code explicitly does not support layer-twice states (#98). No work done, #98 untouched. Pivoting to X-refit-114b20.
