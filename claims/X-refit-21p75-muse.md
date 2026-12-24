---
item: X-refit-21p75-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T07:16Z
branch: muse-heg2d-refit-21p75-20261224
---

**Plan:** SR refit at target cell HEG2D/square_21_P_21_0_75 (upstream PR #16, head f3b79276 checked live 2026-12-24; entrant -13496.0 uHa/e in metadata, -13496.76 passed full checks per index). Same capped extended-SJB architecture as Q-16 57p75 (u/eta/p/ps/w, per-electron cap kept); refit capped state on direct samples with small-step line scan (57p75 pilot showed full SR step overshoots: predicted +1.9, reweighted -0.95 uHa/e). Library checked (capped-displacement-square, stochastic-reconfiguration-step via INDEX text search). No claim existed live 2026-12-24.

**Gate:** update PR #16 in place only if fresh direct/bridge gain >3 SE and >0.3 uHa/e, FD/cusp/compression/export/CI pass. Below gate measured = inconclusive, PR untouched; unresolved = not measured/blocked only.

**Retries:** F-056/F-148 uncapped crowding -- cap kept in fitted state.
