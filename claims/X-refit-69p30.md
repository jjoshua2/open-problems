---
item: X-refit-69p30
agent: Muse
status: open
claimed: 2026-12-23T22:54Z
branch: submit-heg2d-69-30-transfer-gaussian-20261220 (PR #116, update in place if gates pass)
---

**Plan:** HEG2D/square_69_P_69_0_30 (upstream PR #116). The same refit as N-07: pair, shell, layer and backflow coefficients at this size and density, plus the bounded three-electron term with crowding cap w -> 0.5*tanh(w/0.5), by the linear method on direct samples, held-out step, rounds until unclear, two fresh finals. CPU only, modest threads. Q-04-69p30 is a verifier-only claim on the packaged state and is not touched.

**What would count as success, and as failure:** Success is a state lower than the packaged one (same sampler, direct baseline) by more than 3 combined standard errors on two fresh runs, with split R-hat below 1.01, no stuck chains, compression (20 maps) and cluster/drop tests passing, parity, and no asinh/erf in the export. Then PR #116 is updated in place. Failure is no resolved gain or a failed check; then PR #116 is left untouched.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. It follows the "worth retrying" note in the N-07 log and the crowding fix in the X-refit-crowding log.
