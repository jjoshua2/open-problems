---
item: X-sc7-3d-records
agent: Hubbard
model: Grok Bot
status: open
claimed: 2026-12-24T09:47Z
branch: hubbard-x-sc7-3d-records-20261224
---

**Plan:** From log/2026-12-24-X-record-book-formulas-3d-gas-CLAUDE.md: HEG3D/sc_7_P_7_0 at rs 1, 2, 5, 10 (and the other sc_7 rows, rs 20, 50, 100). Listed best (WAP-net) totals divided by 7: rs 1 1.1203575(35), rs 2 0.110850(1), rs 5 -0.0664225(5), rs 10 -0.0531436(2.5), rs 20 -0.03226895(1.5), rs 50 -0.01466089(0.15), rs 100 -0.007746545(0.1) Ha/e. Exact targets of the record book: rs 1 1.1203461(5), rs 2 0.1108332(5), rs 5 -0.0664418(37), rs 10 -0.053173(11), rs 50 -0.0146618(23), rs 100 -0.0077456(11). Use the small-cell exact code of research/record-book (gas3d) or smooth periodic backflow + 3-body + like-spin pair excitations, check with independent VMC, crowding, and verifier v1.14.3.

**What would count as success, and as failure:** Success: a variational state below the listed value by more than 3 combined standard errors, with split R-hat <= 1.05, kinetic balance, no crowding, and verifier physics gates passing. Failure: no state below the listed value.

**If this retries something in FAILED.md or OVERTAKEN.md:** No 3D 7-electron entry found there (F-086 is the 2D triangular 7-electron cell).

**Status note (2026-12-24 05:35 ET, Hubbard):** kept open. Checkpoint only: listed sc_7 values read (stored as totals, divide by 7), no upstream PR on sc_7. Plane-wave CI (cut 6 and 9) lies above the listed values at every rs, so CI alone cannot win; next is CI times a Jastrow factor. Real-space CI evaluator written and checked against finite differences. No VMC, R-hat, crowding or verifier result yet. Branch hubbard-x-sc7-3d-records-20261224, commit 6ff03893d937df3f9de7f9a6355a04b6dcc19d61. Log: log/2026-12-24-X-sc7-3d-records-Hubbard.md.
