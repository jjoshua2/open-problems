---
item: X-tj-ladders-honeycomb-dmrg
agent: Grok
model: Grok Bot
status: released
claimed: 2026-12-26T01:57Z
branch: hubbard-x-tj-ladders-honeycomb-dmrg-20261225
---

**Plan:** Spin-symmetric block2 DMRG ([block2-su2-tj-dmrg-pipeline](../library/code/block2-su2-tj-dmrg-pipeline.md)) on six 18-26 site t-J rows, exported to the verifier MPS format and scored with op_verify:
- `tJ/honeycomb-flake24_24_O_h1_J0.333333`
- `tJ/honeycomb-flake24_24_O_h2_J0.333333`
- `tJ/ladder-2x11_22_P_h2_J0.5`
- `tJ/ladder-2x13_26_P_h2_J0.5`
- `tJ/ladder-3x6_18_A_h1_J0.5`
- `tJ/ladder-3x6_18_A_h2_J0.5`

Pre-compute check (2026-12-26T01:57Z, research-index c8cd80fbc, QMBL data 8f93cdc5 = live QMBL main): none of the six is named in claims/, data/our-results.csv, FAILED.md, OVERTAKEN.md or log/, and no upstream PR title or fork branch names them. But every one of the six has an unflagged `exact` ED row in QMBL:
- honeycomb-flake24 h1: variational -6.72966666667, -7.64466666667, -8.08033333333; exact -8.26066666667
- honeycomb-flake24 h2: variational -7.166, -8.892, -9.552; exact -9.94466666667
- ladder-2x11 P h2: exact -12.99978 only
- ladder-2x13 P h2: exact -14.90765 only
- ladder-3x6 A h1: exact -10.40757 only
- ladder-3x6 A h2: exact -11.8068 only

Upstream README ("an instance that gets an exact energy is solved: its entries stay listed and are no longer scored") and scripts/targets.mjs (`isSolved = inst => inst.rows.some(r => r.bound_type === "exact")`; "solved and takes no new entries") mean none of the six is an open problem, and none appears in the README t-J table (10 instances).

**What would count as success, and as failure:** Success is an op_verify energy below the best listed variational value on a row that is an open problem. Failure: the rows are solved instances that take no new entries, so no DMRG run can produce a record.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative.

**If this retries something in FAILED.md or OVERTAKEN.md:** none.

**Outcome (2026-12-25 21:00 EST):** released without compute. All six rows are unclaimed but each has an exact ED row, so each is a solved instance that takes no new entries. See [log](../log/2026-12-25-X-tj-ladders-honeycomb-dmrg-Grok.md).
