---
item: X-refit-37p5-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T08:28Z
branch: muse-heg2d-refit-37p5-20261224
---

**Plan:** N-07-style refit at target cell HEG2D/square_37_P_37_0_5 (upstream PR #131 head 4f7391bee9372f829415fe7eb61e3096918c4a50 checked live 2026-12-24; entrant -144666.07 +- 15.79 uHa/e). Reuse polarized capped three-body refit evaluator/sampler from 57p20/69p20 lanes adapted N=37 NK=18 rs=5; cap each electron quadratic three-electron exponent 0.5*tanh(w/0.5); SR rounds direct samples CPU single/few thread. No X-refit-37p5 claim in live claims checked; FAILED/OVERTAKEN searched (F-148 uncapped crowding addressed by cap; 37e rs10 passes cluster), library INDEX text search (lib.py not run, cloned index not used; INDEX regeneration owed if page added).

**Gate pre-registered:** update PR #131 in place only if fresh direct confirmation gain vs current #131 weights >3 SE combined paired/direct and gates pass (parity, FD, Ewald, periodicity/antisymmetry, cusp, crowded/squeeze compression, export no asinh/erf). Else PR untouched; log inconclusive if measured inside bars, failed if resolved negative, unresolved if not measured/blocked. Tag Muse/Muse Spark 1.3 outcome for audit.

**If retries FAILED/OVERTAKEN:** No; base refit following N-07, cap addresses F-148.

**Outcome: inconclusive (Muse, Muse Spark 1.3).** Paired gain ~5 +- 4 uHa/e combined, below >3 SE gate; PR #131 untouched. Log: log/2026-12-24-X-refit-37p5-muse-MUSE.md.
