---
title: Independent sampling of a shared angular wavefunction
kind: sampler
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/9d320e2ae899228a3bff39b2bc7f8bf3be8885cf/research/heg-periodic-fields/dilation33/fresh128.py
licence: Apache-2.0
models: HEG2D
formulas: angular-amplitude-midpoint, two-range-gradient-price, guided-translation-anchors
tests: Control trajectory identity, signed stencils and symmetry at 128 on both twists for G and C. Direct G inverse-ratio overlap, weak identities and all deletions. G missed the registered three-error criterion.
experiments: Q-06
experiment_log: X-heg-shared128
added: 2026-12-31, Codex
---

[Commands](https://github.com/jjoshua2/open-problems/blob/9d320e2ae899228a3bff39b2bc7f8bf3be8885cf/research/heg-periodic-fields/dilation33/fresh-plan.md) and [measurements](https://github.com/jjoshua2/open-problems/blob/9d320e2ae899228a3bff39b2bc7f8bf3be8885cf/research/heg-periodic-fields/dilation33/fresh.md) for X-heg-shared128. Given the two frozen fits in [the replay](shared-angular-update.md), evaluate the entire averaged state directly at every proposal with the same parent guide. Use a fused contraction of four fields at each measurement to recover the full local-fit amplitude, the shared replacement and the difference of their gradients. Squaring the difference preserves the cross term. Record the usual local energy independently of the gradient-price identity. Verify each denominator on deletion.

The [crystal implementation](https://github.com/jjoshua2/open-problems/blob/9d320e2ae899228a3bff39b2bc7f8bf3be8885cf/research/heg-periodic-fields/dilation33/freshC.py) preserves signed translation weights and reconstructs the endpoint tests. Its budget differs from the fluid. See X-heg-sharedC128 for that separate check. This procedure requires common nodal support and a scalar translation-invariant update. A changed determinant needs independent direct sampling or a two-sided bridge. No absolute gain can be inferred solely from precision on the paired price.

[Crystal split audit](https://github.com/jjoshua2/open-problems/blob/9ee125e026a70e7ae0612a802832164910ef8adf/research/heg-periodic-fields/dilation33/audit_repeat.py) and [repeat commands](https://github.com/jjoshua2/open-problems/blob/9ee125e026a70e7ae0612a802832164910ef8adf/research/heg-periodic-fields/dilation33/next.md#split-checks-on-the-longer-runs) for X-heg-split-replay. Check the signed denominator independently within each time half and start class. Record the change on deleting each chain, including changes to both denominators. At 1024 cycles all original C11 flags survive. At 4096 the writer passed synthetic fixtures only. A matching arithmetic check can coexist with a mixing failure.
