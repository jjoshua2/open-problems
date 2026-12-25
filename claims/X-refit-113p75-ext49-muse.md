---
item: X-refit-113p75-ext49-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T23:12Z
branch: muse-heg2d-refit-113p75-ext49-20261224
---

**Plan:** HEG2D/square_113_P_113_0_75 (upstream PR #182, packaged capped extended SJB -13444.00 +- 0.72 uHa/e, listed -13424.5). Plain capped three-electron SJB ext49 (8 shells, 5 three-body widths, per-electron cap 0.5*tanh(w/0.5)), seeded function-preserving size transfer from Muse 69P/rs75 ext49 params as data only (eta x69/113, c3 x113/69, radial polynomials refitted to larger Lc), own C kernel adapted from sibling Muse kernel equations (rng_u denominator audited, Ewald/Madelung + 1.4L cutoff audited), SR rounds at target, fresh direct confirmation unused seeds. Searched README/BACKLOG/FAILED/OVERTAKEN/log/claims + library INDEX as text 2026-12-24; library/lib.py not run (cloned index execution-risk check), INDEX text search replicated. Prior X-refit-113p75-muse unresolved with invalid density-scaled rs30 seed; retry condition was packaged/crystal seed -- this uses same-density 69p75 ext49 seed instead, different start. No competing claim; active 21p5/57p75/69p10/sc14rs100 lanes avoided.

**What would count as success, and as failure:** Success: fresh direct confirmation below packaged -13444.00 by >3 combined SE (or paired gain >3SE), gates pass (parity/FD/cusp/squeeze/crowded/R-hat/export .npz, no erf/asinh), then update PR #182 in place, CI validate. Failure: measured below gate = inconclusive if inside bars, failed if resolved above; unresolved if not measured/blocked. PR untouched unless gate passes. Tag Muse/Muse Spark 1.3 outcome.

**Outcome: inconclusive (Muse, Muse Spark 1.3).** Fresh confirmation -13436.17+-5.09 uHa/e vs packaged #182 -13444.00+-0.72; gate not met, PR untouched. Log: log/2026-12-24-X-refit-113p75-ext49-muse-MUSE.md.
