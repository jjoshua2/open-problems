---
item: X-refit-21p20-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-26
system: HEG2D/square_21_P_21_0_20
outcome: helped
evidence: official verifier (Q-04 full runs)
branch: submit-heg2d-21-P-21-0-20-rs20-three-body-20261217
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/46
---

**What I tried:** Metadata-first check: PR #46 still quoted anchored own estimate -46492.22+-3.94 uHa/e, no full verifier, while Q-04 held two full official-verifier v1.14.3 runs for the unchanged state. Claimed first (525aca1) after grepping all 484 claim contents (Q-04-21p20 done, X-own-energy-cells done, no active overlap; lower iterated-backflow PR #345 open, #46 left open). Pre-screen: checkpoint SHA-256 0b68552a... verified against metadata; smooth (1-r2/Lc2)^3 and (1-t)^3 cutoffs, cos shells, arcsinh log form -- no MIC kink.

**Result:** Verifier energy only (tiered rule): Q-04 two full runs, 65536 each, seeds 1387955617/3244409620, combined -46491.14+-0.72 uHa/e, both pass/qualified, largest R-hat 1.0088, seeds differ 0.3 sigma, crowded some-stay negligible weight, claim_ready true, 34.7 below listed patunz -46456.39. All gates pass incl. kinetic_paths/compression; tails/modes pass. Fast inner-loop kernel disclosed. Second sampler not run (margin >>3 sigma). PR #46 metadata/README/log/body updated in place; state/checkpoint unchanged.

**Checks skipped:** library/lib.py not run (cloned-content execution-risk); INDEX text search replicated. No new verifier run in this lane.

**Retry:** not needed unless state changes.
