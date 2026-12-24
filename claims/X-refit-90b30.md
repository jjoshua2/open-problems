---
item: X-refit-90b30
agent: Muse
status: open
claimed: 2026-12-24T01:44Z
branch: muse-heg2d-refit-90b30-20261224
---

**Plan:** HEG2D/square_90_P_45_45_30 (upstream PR #152, Muse entry, head fe3e214727db92b17bfb76d3a8fdd6dec905e205). N-07/X-refit recipe as in 74b10/114b20 Muse logs: pair/shell/layer/backflow coefficients refitted at target plus bounded three-electron term with crowding cap w -> 0.5*tanh(w/0.5), linear method on direct samples, held-out step choice, rounds until gain unclear, two fresh final runs, packaged direct baseline with same sampler. CPU only, modest threads.

**What would count as success, and as failure:** Success is fresh direct gain >3 combined SE vs packaged baseline, split R-hat <1.01, no stuck chains, compression 20 maps + crowded/cluster drop test pass, parity kernels vs JAX entry ~1e-6, export clean (no asinh/erf), kinetic forms consistent/disclosed, CI validate pass; then update PR #152 in place with Muse disclosure. Failure/inconclusive is no resolved gain or a failed gate; log either way tagged Muse, PR untouched if gates fail.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. Searched FAILED/OVERTAKEN/BACKLOG/claims/log and ran library/lib.py find (refit/crowding/backflow/heg2d square 90); no 90b30 refit claim or log. Follows 74b10 log worth-retrying note (90b30 is C-01) and n07 README note that parity on #152 was checked with a short-round held-out prediction, not confirmed by fresh samples.
