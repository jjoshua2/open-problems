---
item: X-refit-69p5-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T08:05Z
branch: muse-heg2d-refit-69p5-20261224
---

**Plan:** N-07-style refit at target cell HEG2D/square_69_P_69_0_5 (upstream PR #136 head 3734dff, entrant -144298.23 +- 16.44 uHa/e). Reuse polarized refit evaluator (u, eta, p, c3, per-electron cap 0.5*tanh(w/0.5)), SR rounds direct samples, CPU single thread. No prior claim; FAILED/OVERTAKEN searched, library INDEX checked in sibling lanes (capped-three-body-sjb-kernel). Mark approved running all code/submitting own PRs.

**Success/failure:** fresh direct gain >3 SE combined paired, gates pass (parity, FD, Ewald, symmetry, cusp, crowded/squeeze compression, export), update #136 in place. Else log inconclusive (measured inside bars) / failed (resolved negative), PR untouched. unresolved = not measured/blocked.
