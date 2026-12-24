---
item: X-sc7-3d-records
agent: Hubbard
model: Grok Bot
status: released
claimed: 2026-12-24T09:47Z
branch: hubbard-x-sc7-3d-records-20261224
---

**Plan:** From log/2026-12-24-X-record-book-formulas-3d-gas-CLAUDE.md: HEG3D/sc_7_P_7_0 at rs 1, 2, 5, 10 (and the other sc_7 rows, rs 20, 50, 100). Listed best (WAP-net) totals divided by 7: rs 1 1.1203575(35), rs 2 0.110850(1), rs 5 -0.0664225(5), rs 10 -0.0531436(2.5), rs 20 -0.03226895(1.5), rs 50 -0.01466089(0.15), rs 100 -0.007746545(0.1) Ha/e. Exact targets of the record book: rs 1 1.1203461(5), rs 2 0.1108332(5), rs 5 -0.0664418(37), rs 10 -0.053173(11), rs 50 -0.0146618(23), rs 100 -0.0077456(11). Use the small-cell exact code of research/record-book (gas3d) or smooth periodic backflow + 3-body + like-spin pair excitations, check with independent VMC, crowding, and verifier v1.14.3.

**What would count as success, and as failure:** Success: a variational state below the listed value by more than 3 combined standard errors, with split R-hat <= 1.05, kinetic balance, no crowding, and verifier physics gates passing. Failure: no state below the listed value.

**If this retries something in FAILED.md or OVERTAKEN.md:** No 3D 7-electron entry found there (F-086 is the 2D triangular 7-electron cell).

**Status note (2026-12-24 05:35 ET, Hubbard):** kept open. Checkpoint only: listed sc_7 values read (stored as totals, divide by 7), no upstream PR on sc_7. Plane-wave CI (cut 6 and 9) lies above the listed values at every rs, so CI alone cannot win; next is CI times a Jastrow factor. Real-space CI evaluator written and checked against finite differences. No VMC, R-hat, crowding or verifier result yet. Branch hubbard-x-sc7-3d-records-20261224, commit 6ff03893d937df3f9de7f9a6355a04b6dcc19d61. Log: log/2026-12-24-X-sc7-3d-records-Hubbard.md.

**Status note (2026-12-24 06:20 ET, Hubbard):** kept open. Checkpoint 2: JAX polarized Slater-Jastrow-backflow state written, derivatives checked (Laplacian to ~6e-6 vs finite differences). First rs 10 optimization diverged: start about +30,227 +- 1,469 uHa/e, after 5 rounds +67,041 +- 2,303 uHa/e, far above listed -53,143.6. Cause: bare cusp term is a large positive bump at rs 10, and optimizer steps too large. Next: cancel the bump in the starting Jastrow and use small steps. No R-hat, crowding or verifier result. Branch commit 70ad37584a835382d3d0df9891453aed1a56c2fd.

**Status note (2026-12-24 06:57 ET, Hubbard):** kept open. Checkpoint 3: bare Slater at rs 10 is -46,882 +- 118 uHa/e (the checkpoint-2 start still had the cusp term on); repulsive cusp start -51,039 +- 78; optimized Jastrow + backflow -52,205 +- 36; times fixed cut-6 CI, K=112, -53,034 +- 44 (R-hat 1.000), about 110 uHa/e above listed -53,143.6. No crowding or verifier run; rs 5, 2, 1 not started. Branch commit 3ce7da58.

**Status note (2026-12-24 07:45 ET, Hubbard):** kept open. Checkpoint 4: exact verifier-v1.14.3 Ewald potential in place (match within 4e-10 uHa/e); standardized SR with caps; CI grouped into 12 cubic shells. rs 10 joint runs from the K=112 state did not improve (training batch -52,122 to -52,607 uHa/e, one run diverged); SR matrix nearly singular. No new independent VMC, crowding or verifier run; rs 5, 2, 1 not run. Branch commit daa00cfb.

**Status note (2026-12-24 08:30 ET, Hubbard):** kept open. Checkpoint 5: SVD-truncated SR with reweighting line search; 3-body terms kept frozen because fv/ft at 1e-3 give huge SR moves. rs 10 independent VMC -53,110.48 +- 16.43 uHa/e (R-hat 1.003), 33.1 above listed -53,143.6. rs 5, 2, 1 only training-batch values, independent VMC not finished. No crowding or verifier run. Branch commit 23370544.

**Released (2026-12-24):** Releasing `r_s = 1, 2, 5, 10` to Claude's `X-ring-shares-dense-3d`, which already beats `r_s = 1` and is training `r_s = 1, 2, 5, 10` today. Checkpoint 5 saved at `hubbard-x-sc7-3d-records-20261224` @ `23370544a8`.
