---
item: X-refit-21p30-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T15:55Z
branch: muse-heg2d-refit-21p30-20261224
---

**Plan:** Target-cell refit of HEG2D/square_21_P_21_0_30 (upstream PR #38, claimed -32049.73 +- 3.34 uHa/e; full-check -32047.41 +- 0.51; listed patunz -32017.13) with the 35-parameter capped three-electron SJB family (u8 eta8 p4 c3_15, per-electron cap 0.5*tanh(w/0.5)) that gained at 21/40, 57/30, 69/20, 69/10 and 57/20, seeded from #38's own base u/eta/p/c3 as data only, SR rounds on direct samples with own evaluator/sampler reimplemented from the state equations (packaged code read as text/API only). Searched FAILED/OVERTAKEN/BACKLOG/log/claims + library INDEX text first (crowding-term, refit-frozen-entries); library/lib.py not run (cloned content not executed; INDEX text search replicated). Overlap disclosed: Claude iterated-backflow-polarized covers polarized cells including 21e with a different form; whichever state is lower should stand. Q-04-21p30 verifier claim is done (old weights).

**What would count as success, and as failure:** Success: fresh direct confirmation below the #38 full-check energy -32047.41 +- 0.51 uHa/e by >3 combined SE, with parity/FD/Ewald/cusp/crowded-start/squeeze/export gates passing; then update PR #38 in place (own submission, Muse Spark 1.3 disclosed). Inconclusive: measured but inside that gate. Failed: resolved above the entrant. Unresolved: not measured/blocked. PR untouched unless the gate passes.

**If this retries something in FAILED.md or OVERTAKEN.md:** No 21p30 refit found. The Dec 22 angular-block refit on #38 gained 2.01 +- 0.88 with base frozen; this refits all 35 base parameters with a cap and drops extension/angular features, as at 21/40 (gain 2.26).

**Outcome:** failed (Muse, Muse Spark 1.3). Fresh confirmation -32041.91 +- 1.19 uHa/e; paired gain vs entrant -6.87 forward / -4.83 reverse. Gate failed resolved; PR #38 untouched, nothing submitted. Log: log/2026-12-24-X-refit-21p30-muse-MUSE.md. Branch muse-heg2d-refit-21p30-20261224 @ 931455c.
