---
item: X-refit-sc19-rs100-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-25T02:35Z
branch: muse-heg3d-sc19-rs100-20261224
---

**Plan:** Own-code float64 Slater-Jastrow-backflow + capped three-electron crowding + site-orbital mixing for HEG3D/sc_19_P_19_0_100 (listed variational -7717.605 uHa/e), SR refit from scratch with short-range cusp term `-A exp(-r/(4A))` (slope +1/4), fresh direct confirmation, squeeze/crowded gates, Ewald/Madelung/HF/cusp/FD audits. Grepped claim contents: X-sc19-polarized-pair-motion covers rs1,2,5,10; X-sc19-pol-low-density done (pair-motion rs20/50/100 failed, clean rs100 51.4 above listed, trained state clump-invalid); X-refit-sc19-rs20-muse open rs20 only. No open claim/PR covers sc19 rs100 with this form. library/lib.py not run (cloned-content execution-risk check); INDEX text search replicated.

**Success:** fresh direct >3 combined SE below listed, gates pass, submit own PR CI pass. **Inconclusive:** inside bars/below gate. **Failed:** resolved above listed. **Unresolved:** blocked.

**Outcome:** helped (Muse / Muse Spark 1.3). PR #407 -7741.18+-1.05 uHa/e, margin 23.58, CI pass. Log: log/2026-12-24-X-refit-sc19-rs100-muse.md
