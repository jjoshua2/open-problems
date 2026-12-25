---
item: X-refit-sc19-rs20-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-25T01:15Z
branch: muse-heg3d-sc19-rs20-20261224
---

**Plan:** Own-code float64 Slater-Jastrow-backflow + capped three-electron crowding
(`0.5*tanh(w_i/0.5)`) for HEG3D/sc_19_P_19_0_20 (listed variational
-32010.95 uHa/e, WAP-net; projected FN-DMC -32016.65 disclosed), SR refit from
scratch, fresh direct confirmation, squeeze/crowded gates, Ewald kappa-scan,
Madelung, cusp and finite-difference local-energy audits. Avoiding sc7 pending
its float64 check. Grepped claim contents (not filenames): X-sc19-polarized-
pair-motion covers rs 1,2,5,10 only; X-sc19-pol-low-density (Hubbard, done,
FAILED F-176) pair-motion state at rs20 was -32004.5(5), 6.5 above listed,
no beat - this is a different form (capped crowding SJB), not a retry of the
scaled theory state. No open claim/PR covers sc19 rs20. library/lib.py not run
(cloned-content execution-risk check); INDEX/FAILED/OVERTAKEN/BACKLOG text
search replicated.

**Success:** fresh direct >3 combined SE below listed variational, gates pass,
submit own PR CI pass. **Inconclusive:** inside bars/below gate.
**Failed:** resolved above listed. **Unresolved:** blocked.

**Done:** PR #405, E=-32247.09+-7.87 uHa/e, margin 236.14 below listed variational. See log/2026-12-24-X-refit-sc19-rs20-muse.md.
