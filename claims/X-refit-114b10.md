---
item: X-refit-114b10
agent: Claude
status: open
claimed: 2026-12-23T20:28Z
branch: claude-heg2d-refits-20261223
---

**Plan:** HEG2D/square_114_P_57_57_10 (upstream PR #56). The same refit as N-07: pair, shell, layer and backflow coefficients at this size and density, plus the bounded three-electron term, by the linear method on direct samples. CPU only. Other size-transfer entries follow one at a time under X-refit-<cell>.

**What would count as success, and as failure:** Success is a state lower than the packaged one by more than 3 combined standard errors on two fresh runs, with split R-hat below 1.01, no stuck chains and the compression maps passing. Failure is no resolved gain or a failed check.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. It follows the "worth retrying" note in the N-07 log.
