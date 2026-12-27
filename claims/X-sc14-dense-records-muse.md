---
item: X-sc14-dense-records-muse
agent: Muse
model: Muse Spark 1.3
status: done
claimed: 2026-12-27
branch: submit-heg3d-sc14-dense-20261227 (per-cell branches)
---

**Plan:** Mark pivot 2026-12-27: existing entries good enough, break different records. Submit the six HEG3D/sc_14_P_7_7 rs 0.1, 0.2, 0.3, 0.4, 0.6, 0.7 states from X-sc14-very-dense (Hubbard/Grok Bot, done, branch hubbard-x-sc14-very-dense-20261224 @0e9a4f5), which have one full verifier v1.14.3 seed-1 run each (65,536 samples, qualified, all 9 physics gates pass incl kinetic_paths/compression) below listed patunz by 2,255-29,188 uHa/e (3.85-13.93 combined SE), no open entry on any cell. Verify checkpoint hashes vs scorecards, pre-screen already in scorecards, tiered rule: margin >>3 sigma so --second optional; quote verifier energies only. Open NEW PR per cell disclosing Grok origin + Muse packaging at owner direction. Old PRs untouched.

**Overlap check:** X-sc14-very-dense done (research only, no PR); X-heg3d-small-dense-sweep open covers sc7/sc14 rs10/rect36, not these cells; Q-04-3d-dense-second-runs covers entered rs>=0.5 siblings, not these. BACKLOG/FAILED/OVERTAKEN/library INDEX: no entry for these cells.

**Success:** PRs opened with verifier energies below listed, CI validate pass. **Failure:** hash mismatch / CI fail / cell already entered.

**Done 2026-12-27:** PRs #595-#600 opened, CI validate pass all six. Log: log/2026-12-27-X-sc14-dense-records-muse.md
