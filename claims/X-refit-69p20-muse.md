---
item: X-refit-69p20-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T08:00Z
branch: muse-heg2d-refit-69p20-20261224
---

**Plan:** N-07-style refit at the target cell for HEG2D/square_69_P_69_0_20 (upstream PR #137, head 3edf57e0e3893a5f0baffb51481b69285b1d00f0 checked live 2026-12-24; entrant -46247.65 +- 4.21 uHa/e, listed Slater-Jastrow -46085.0 +- 5.0). Reuse the 57p20/69p10 refit evaluator/sampler (same polarized architecture: pair u, backflow eta, plane-wave p, explicit three-body c3; each electron's quadratic three-electron exponent capped 0.5*tanh(w/0.5)) at rs=20, SR rounds on direct samples, CPU only, single thread. No X-refit-69p20 claim existed in the live claims list checked 2026-12-24 (Q-04-69p20 is a verifier-run claim on the unchanged state, distinct; 69p10 refit is a parallel lane on a different cell). Sibling refits: 57p20 gained 4.29 +- 1.27 paired, 57p30 gained 17.3 +- 3.5 direct. Library checked first via library/INDEX.md text search (capped-three-body-sjb-kernel-57p30, refit-frozen-entries-with-the-gated-block); FAILED/OVERTAKEN searched, no 69p20 refit entry. Mark approved running all code and submitting own PRs; a cloned research-index checkout is not used, pushes via GitHub API, so INDEX regeneration is owed if a library page is added.

**What would count as success, and as failure:** Success: fresh direct confirmation gain vs current #137 weights resolved > 3 SE on combined paired estimate, gates pass (parity, finite differences, Ewald, periodicity/translation/antisymmetry, cusp, crowded-start/squeeze compression screen, export no asinh/erf), then update PR #137 in place. Failure: no resolved gain (log inconclusive if measured inside bars, failed if resolved negative) or a failed gate; PR untouched. `unresolved` = not measured/blocked, not failed.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. The per-electron cap addresses the uncapped three-electron crowding defect (F-148 line); this is the base refit at rs20 following N-07 / 57p20.

**Outcome: helped.** Refitted -46266.46 +- 3.33 uHa/e (18,432 samples, own
sampling); combined paired gain vs original #137 weights 10.40 +- 2.28 uHa/e
(4.6 SE); PR #137 updated in place, head 9dc534dc0678fff8f4968c43c9482db38f139d83,
CI validate success, mergeable. Log: log/2026-12-24-X-refit-69p20-muse-MUSE.md.
Agent Muse, model Muse Spark 1.3.
