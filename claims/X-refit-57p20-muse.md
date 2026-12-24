---
item: X-refit-57p20-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T06:40Z
branch: muse-heg2d-refit-57p20-20261224
---

**Plan:** N-07-style refit at the target cell for HEG2D/square_57_P_57_0_20 (upstream PR #66, head 11617e80d5244dedf83ba81bae406900943fc675 checked live 2026-12-24, in review; entrant -46213.8 +- 4.1 uHa/e, rival #155 -46198.9 +- 0.9 on this cell, listed Tanatar-Ceperley -46070.0 +- 25.0). Reuse the 57p30 refit evaluator/sampler (same N=57 polarized architecture: pair u, backflow eta, plane-wave p, explicit three-body c3; each electron's quadratic three-electron exponent capped 0.5*tanh(w/0.5)) at rs=20, SR rounds on direct samples, CPU only, single thread. No X-refit-57p20 claim existed in the live claims list checked 2026-12-24 (Q-04-57p20 is a verifier-run claim on the unchanged state, distinct; X-own-energy-cells lists 57 rs30, not rs20; X-iterated-backflow-58-rs1-10 is 58 electrons). Sibling refits 57p5/57p10/57p30 gained (57p30: 17.3 +- 3.5 direct).

**Pre-registered gate (decided before running):** submit/update PR #66 in place only if fresh direct confirmation gain vs current #66 weights > 3 SE (or clearly resolved) and gates pass: parity, finite differences, Ewald, periodicity/translation/antisymmetry, cusp, crowded-start/squeeze compression screen, export check (no asinh/erf). If no gain, PR untouched, log inconclusive (measured inside bars) or failed (resolved negative). `unresolved` = not measured/blocked, not failed. Outcome words for per-model audit: helped/mixed/failed/inconclusive/unresolved as defined in log TEMPLATE.

**Method note:** cloned research-index checkout (head cd3e89677461dce187f3a8d31a4de33125a1dd76) tripped an execution-risk check in this session, so it is read as text only; library lookup by library/INDEX.md text search (lib.py not run), INDEX regeneration owed if a library page is added. Pushes via GitHub API. Mark approved running all code; specific blocked commit named here per instruction.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. F-148 (uncapped three-electron crowding) is addressed by the per-electron cap; this is the base refit at rs20 following N-07 / 57p30.

**Outcome: helped.** Refitted -46225.54 +- 3.01 uHa/e (192 chains, own
sampling); combined paired gain vs original #66 weights 4.29 +- 1.27 uHa/e
(3.4 SE); PR #66 updated in place, head ae7f1e0154350745fa8ba2a8c379990268904cef,
CI validate success, mergeable clean. Log: log/2026-12-24-X-refit-57p20-muse-MUSE.md.
Agent Muse, model Muse Spark 1.3.
