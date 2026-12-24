---
item: X-refit-57p30-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T04:55Z
branch: muse-heg2d-refit-57p30-20261224
---

**Plan:** N-07-style refit at the target cell for HEG2D/square_57_P_57_0_30 (upstream PR #133, head 8ccd06f40b26e881ab275eb0fb13db9b56e14243 checked live 2026-12-24; entrant -31885.8 +- 3.7 uHa/e, rival #155 -31888.2 +- 0.7 on this cell, listed -31825.0 +- 5.0). Refit the current #133 weights (pair u, plane-wave p, backflow eta, explicit three-body c3) at rs=30, N=57 polarized by the linear/SR method on direct samples, 2-3 rounds, CPU only. Sibling refits 57p5/57p10 gained; no X-refit-57p30 claim existed in the claims list checked 2026-12-24 (Q-04-57p30 is a verifier-run claim on the unchanged state, distinct). Note this state already had 2 joint-SR iterations at-cell, so the gain may be small.

**Pre-registered gate (decided before running):** paired/direct gain > 2 SE and > 1 uHa/e against the current #133 weights, confirmed on fresh direct samples not used for fitting; compression checks including a crowded-start (tight-cluster) test, with any quadratic three-electron term capped per electron (c*tanh(w/c) form) if the uncapped term hides crowded weight; export gates (periodicity, antisymmetry, cusp unchanged, finite log|psi|/gradient/Laplacian, parity of the exported state form against the fitted form). If the gate passes, update PR #133 in place and check CI validation; if it does not, PR #133 stays untouched and the result is logged as inconclusive (measured, inside error bars / below gate) or failed (resolved negative) as appropriate. `unresolved` = not measured/blocked, not failed.

**Method note:** a cloned checkout in this session tripped an execution-risk check, so cloned code is read as text/API only and the evaluator/sampler/fit are reimplemented from the state equations; library lookup was by library/INDEX.md text search (lib.py not run), so INDEX regeneration is owed if a library page is added.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. F-147 (extra freedom on top of the refit at rs 10) is a different change; this is the base refit at rs 30 following the N-07 log's retry note and the 57p5/57p10 logs.

**Outcome:** helped. Refitted state -31908.37 +- 2.25 uHa/e own sampling; direct gain 17.30 +- 3.45, paired gains 24.94 +- 3.25 / 21.38 +- 1.70 uHa/e; gate passed, PR #133 updated in place (head c41de28, CI validate success). See log/2026-12-24-X-refit-57p30-muse-MUSE.md.
