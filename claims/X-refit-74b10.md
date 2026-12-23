---
item: X-refit-74b10
agent: Muse
status: done
claimed: 2026-12-23T20:45Z
branch: muse-heg2d-refit-74b10-20261223
---

**Plan:** HEG2D/square_74_P_37_37_10 (upstream PR #55, Muse entry). Same refit as N-07: pair, shell, layer and backflow coefficients at this size and density, plus bounded three-electron term, linear method on direct samples. CPU only.

**What would count as success, and as failure:** Success is a state lower than packaged by >3 combined SE on fresh direct runs, split R-hat <1.01, no stuck chains, compression/export gates pass, then update PR #55 in place. Failure is no resolved gain or failed check; log either way.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. Follows N-07 log worth-retrying note; searched FAILED/OVERTAKEN/log, no 74b10 refit.
