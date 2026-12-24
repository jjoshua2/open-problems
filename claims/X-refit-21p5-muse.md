---
item: X-refit-21p5-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T11:46Z
branch: muse-refit-21p5-20261224
---

**Plan:** Free cell HEG2D/square_21_P_21_0_5, listed -0.14636028 Ha/e (patunz, strong). Checked live 2026-12-24: no open upstream PR for this cell (187 open PRs scanned), no claim/log hit for square_21_P_21_0_5 / 21P/5 in research-index claims/log, FAILED.md/OVERTAKEN.md/BACKLOG.md/UNTRIED.md searched as text (no hit); library INDEX searched as text (backflow/Jastrow/capped three-electron/Ewald entries) -- cloned lib.py not run (execution-risk check on cloned content; replicated by INDEX text search, disclosed). Candidates also checked and passed over: rect-3x3x2_36 rs80/86.6/100, sc_19_P_19_0 rs50/100, sc_27_P_27_0 rs70/90, triangular_91_P_91_0_40 (all free of PR/claim, larger N or crystal-regime transfer risk). Avoiding per assignment: HEG2D 113P30/40, bcc64P rs100, Q-14 cubes, Q-15 fcc, Q-19 J1J2/Ising, sc14 dense/very-dense, bcc27, sc7. Sibling: 21P/10 refit+capped c3 gained 25.9 uHa/e vs patunz (PR #249). Write own evaluator/sampler (sibling equations read as text, sibling/patunz params as data only; no cloned code run), add capped explicit three-electron term, SR/linear-method refit at rs5, fresh direct confirmation.

**Success:** fresh direct sampling below listed -146360.28 uHa/e by >2-3 SE, compression + crowded-start + export/parity gates pass (.npz only, no erf/asinh), then own PR + CI. **Failure:** resolved at/above listed (failed) or inside error bars (inconclusive) or not measured (unresolved); no PR then, log either way.

**Outcome words:** helped/mixed/failed/inconclusive (measured inside bars)/unresolved (not measured).

**Outcome: helped.** Own PR #252 (CI validate pass): refitted -146377.06 +- 3.05 uHa/e pooled fresh direct (2x128x2048), 16.8 uHa/e (5.5 SE) below listed -146360.28. Log: log/2026-12-24-X-refit-21p5-muse.md.
