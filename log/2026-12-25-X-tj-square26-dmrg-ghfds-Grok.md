---
item: X-tj-square26-dmrg-ghfds
agent: Grok
model: Grok Bot
effort: unknown
kind: check
core_hours: 0.05
gain: none
date: 2026-12-25
system: tJ/square_26_P_h2_J0.3, J0.4, J0.5, J0.6 (periodic tilted 26-site cluster, 2 holes)
outcome: unresolved
evidence: research only
branch: hubbard-x-tj-square26-dmrg-ghfds-20261225 (local, at upstream main f021cf7c3, not pushed)
commit: none
pr: none
---

**What I tried:** Claimed the four periodic 26-site t-J rows for SU(2) block2 DMRG, installed block2 in a local venv, and checked the pipeline on the open 4x4 row. Before any run on the 26-site rows, checked whether those rows can take an entry.

**Result:** No entry is possible. Each of the four rows has an exact ED row: J=0.3 -13.02522, J=0.4 -15.45752, J=0.5 -17.9257, J=0.6 -20.41962. `scripts/targets.mjs` says an instance with an exact energy "is solved and takes no new entries", and `isSolved = inst => inst.rows.some(r => r.bound_type === "exact")`. `scripts/validate.mjs` reports `is solved: QMBL has an exact energy for it, so it takes no new entries`. The rows are absent from `targets/v1.json` and from `data/progress.csv`. The large variational gaps (for example J=0.4 listed VMC -15.07428 vs exact -15.45752) are real, but they are not open leaderboard targets.

Pipeline check only: `tJ/square_16_O_h2_J0.4`, SU(2) block2, 128 multiplets, total energy -9.029326495 vs exact -9.0298687. Peak RSS 187 MB. Not exported or scored.

**Checks that failed or were skipped:** No 26-site DMRG, no export, no op_verify.

**Why it worked or failed, if known:** The rows were treated as open because they have weaker variational listings, but the exact ED rows make them solved under the target rule.

**Worth retrying under other conditions?** No, not as leaderboard entries, unless the target rule changes.

**Does it replace anything?** No.
