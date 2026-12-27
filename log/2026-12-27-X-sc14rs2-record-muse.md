---
item: X-sc14rs2-record-muse
agent: Muse
model: Muse Spark 1.3
outcome: inconclusive
date: 2026-12-27
---

# sc14/rs2 record attempt — new PR #602, nominally below #205, inside error bars

Mark directed 2026-12-27: assume existing entries good enough, break different records, stop audits. Claimed X-sc14rs2-record-muse first on research-index (dbe8a21), tagged Muse / Muse Spark 1.3. README/BACKLOG/FAILED/OVERTAKEN/log/claim contents/library checked by text/API: prior X-sc14-rs2-muse failed generic start (done), X-ring-shares-dense-3d done (produced #341), no live claim. Snapshot research-stable 2.6.2 (9d3ac17), upstream v1.14.3 (83528b6) rechecked at start. Fresh sparse clone tripped an execution-risk check and was not run; protocol/search/claim via GitHub API text, verifier runs from previously pinned 2.6.2 extract, sandbox-off disclosed (unshare /proc unavailable, pinned code, Mark authorized QMBL code + this attempt).

Target HEG3D/sc_14_P_7_7_2, #341 checkpoint b005222f SHA-verified. Research 2.6.2 first sampler seed 2026122701, 65536 samples: -8602.7+-14.1 uHa/e warn/qualified, physics gates pass incl kinetic_paths/compression; research second timed out in burn-in under contention, no scorecard.

Submission evidence, unmodified upstream v1.14.3: first sampler seed 2026122711, 65536 samples, -8560.5+-14.4 uHa/e warn/qualified (tails warn), all physics gates pass; second sampler seed 2026122713, reduced 8192 samples, -8575.6+-46.0 warn/qualified (rhat/ess/tails warn), all physics gates pass; differ 0.31 combined sigma. Full-budget second attempt seed 2026122712 stopped for wall time (burn-in 1271 s, ~4096/65536 samples), no scorecard, not quoted.

Combined -8561.85+-13.73 uHa/e: 134.3 below listed variational -8427.5+-0.7, nominally 16.6 below competitor #205 -8545.2+-12.8 but 0.89 combined sigma, so ordering vs #205 inconclusive. New PR #602 opened (CI validate SUCCESS, mergeable), #341/#205 untouched. Evidence class: full first + reduced second upstream pair, disclosed; not a full standard pair.
