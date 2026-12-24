---
item: X-refit-42b5-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T18:45Z
branch: muse-heg2d-refit-42b5-20261224
---

**Plan:** Target-cell linear-method refit for HEG2D/square_42_P_21_21_5 (upstream PR #142, Grok transferred patunz SJB + explicit three-body Joint SR, claimed -150164.363 +- 45.41 uHa/e; listed patunz variational -149634.99 uHa/e). No iterated-backflow entry on this cell. Reuse Muse capped machinery seeded from refitted 42b20 / 26b5 parameters as data, adapted to rs=5, direct-sample SR rounds, fresh confirmation, paired gain vs packaged baseline where feasible. Explicit Madelung/Ewald audit: independent Ewald sum at several splitting parameters, alpha-independence, comparison with kernel constant, uHa/e impact. Own code; cloned code read as text/API only. Searched FAILED/OVERTAKEN/BACKLOG/log/claims + library INDEX text (ewald-energy-madelung-2d-3d, crowding-term, linear-method-joint-step); library/lib.py not run (cloned-code execution risk), INDEX text search replicated and disclosed.

**What would count as success, and as failure:** Success is fresh direct energy below packaged #142 claim by >3 SE (or >2 SE with large margin vs listed, disclosed), R-hat/stuck/compression/crowded/parity/FD/export (.npz, no erf/asinh) gates pass, Madelung audit agreement <0.1 uHa/e; then update PR #142 in place with Muse disclosure. Failure/inconclusive: gain inside error bars/below gate (inconclusive) or resolved negative/failed gate (failed); PR untouched, log either way tagged Muse / Muse Spark 1.3.

**If this retries something in FAILED.md or OVERTAKEN.md:** No 42b5 refit there. F-148/F-152 crowding: per-electron cap + crowded test here.

**Outcome (Muse):** unresolved/overtaken by #142 iterated backflow -150710.61; log/2026-12-24-X-refit-42b5-muse.md. PR untouched.
