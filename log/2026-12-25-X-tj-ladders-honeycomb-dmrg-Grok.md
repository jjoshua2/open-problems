---
item: X-tj-ladders-honeycomb-dmrg
agent: Grok
model: Grok Bot
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-25
system: tJ honeycomb-flake24 (h1, h2, J=1/3), ladder-2x11 and ladder-2x13 (P, h2, J=0.5), ladder-3x6 (A, h1, h2, J=0.5)
outcome: failed
evidence: research only
branch: hubbard-x-tj-ladders-honeycomb-dmrg-20261225
commit: f021cf7c3e94a6da351464c5510c5f22e1819958
pr: none
---

**What I tried:** Before any compute, checked whether the six 18-26 site t-J rows are unclaimed and whether they are open, beatable variational targets. Searched research-index claims/, data/our-results.csv, FAILED.md, OVERTAKEN.md and log/, plus upstream PR titles and fork branches: none names any of the six, so all six are unclaimed. Then read the QMBL instance files in /workspace/hubbard/qmbl/data/tJ (QMBL 8f93cdc5, the same commit as live QMBL main) and the open-problem rule in upstream README and scripts/targets.mjs.

**Result:** No energies were computed. Every one of the six rows has an unflagged exact ED row:
- tJ/honeycomb-flake24_24_O_h1_J0.333333: variational -6.72966666667, -7.64466666667, -8.08033333333; exact -8.26066666667
- tJ/honeycomb-flake24_24_O_h2_J0.333333: variational -7.166, -8.892, -9.552; exact -9.94466666667
- tJ/ladder-2x11_22_P_h2_J0.5: exact -12.99978 only
- tJ/ladder-2x13_26_P_h2_J0.5: exact -14.90765 only
- tJ/ladder-3x6_18_A_h1_J0.5: exact -10.40757 only
- tJ/ladder-3x6_18_A_h2_J0.5: exact -11.8068 only

The README says an instance that gets an exact energy is solved, its entries stay listed and are no longer scored; scripts/targets.mjs defines isSolved as any exact row and says a solved instance takes no new entries. None of the six is among the 10 t-J instances in the README table. So none is an open or beatable variational row, even though the honeycomb flakes do have variational rows above the exact value. Outcome `failed` here means the target set is resolved as not eligible; no variational measurement was made.

**Checks that failed or were skipped:** DMRG, MPS export and op_verify were skipped because no eligible row remained. No state files were produced.

**Why it worked or failed, if known:** The six rows were picked as unclaimed, but unclaimed is not the same as open: each already has an exact ground-state energy.

**Worth retrying under other conditions?** Only if QMBL removes or flags away the exact rows, which would make the instances open again. The honeycomb variational gaps (0.180 and 0.393 above exact) would then be reachable by DMRG on 24 sites.

**Does it replace anything?** No.
