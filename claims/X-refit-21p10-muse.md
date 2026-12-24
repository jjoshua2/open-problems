---
item: X-refit-21p10-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T07:45Z
branch: muse-refit-21p10-20261224
---

**Plan:** Free cell HEG2D/square_21_P_21_0_10, listed -0.0853877 Ha/e (patunz). No open PR and no live refit claim for this cell (checked 2026-12-24; old branch heg2d-21p10-submission is a transfer-only packaged state, never posted). Library INDEX searched as text first (refit-frozen-entries-with-the-gated-block, projected-three-electron-field, crowding-term, compression-gate); FAILED/OVERTAKEN/log searched as text, no 21p10 refit. Refit at target with N-07 recipe (pair/shell/layer/backflow + bounded/capped three-electron term, linear-method rounds), fresh direct confirmation, submit own PR only if gates pass. Transfer-only candidate previously lost by ~20.6 uHa/e and will not be posted.

**Success:** fresh direct sampling below listed by >2-3 SE, R-hat acceptable, compression + crowded-start pass (three-electron term capped per electron), clean export (no asinh/erf), parity, CI validate pass. **Failure:** resolved at/above listed (failed) or inside error bars (inconclusive); no PR then.

**Outcome words:** helped/mixed/failed/inconclusive (measured inside bars)/unresolved (not measured).

**Outcome: helped.** Own PR #249 (CI validate pass): refitted
-85413.58 +- 4.41 uHa/e fresh direct (128x256), 25.9 uHa/e (5.9 SE) below
listed -85387.7; paired gains 28.44 +- 4.57 / 32.67 +- 3.96 uHa/e vs the
starting weights. Log: log/2026-12-24-X-refit-21p10-muse.md.
