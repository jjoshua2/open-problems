---
item: X-refit-113p20
agent: Muse
status: open
claimed: 2026-12-23T22:56Z
branch: muse-refit-113p20-20261223
---

**Plan:** HEG2D/square_113_P_113_0_20 (upstream PR #114, Muse classic size-transfer entry, claimed about -0.04613128 Ha/e). Same N-07/X-refit recipe as claude-heg2d-refits-20261223 @ bc6e0f1ad21e2f312aca60b3de92988d229f0164: pair/shell/layer/backflow + bounded three-electron term with crowding cap c=0.5 (ct/tcap), linear method on direct samples, held-out step choice, pipe sample/refit rounds until gain unclear, two fresh finals. Packaged direct baseline measured with same sampler. Update PR #114 in place only if gates pass; otherwise log negative, PR untouched.

**What would count as success, and as failure:** Success is final lower than packaged direct by >3 combined SE on two fresh runs, split R-hat <1.01, no stuck chains, compression 20 maps + crowded/cluster drop test pass, parity kernels/JAX entry, export clean (no asinh/erf), kinetic forms consistent/disclosed. Failure is no resolved gain or a failed gate.

**If this retries something in FAILED.md or OVERTAKEN.md:** No entry for 113p20 refit found 2026-12-23; follows N-07/X-refit gains on 37p10/42b10/57p10/57p5/74b10.
