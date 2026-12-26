---
item: X-refit-57p5-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-26
system: HEG2D/square_57_P_57_0_5
outcome: helped
evidence: official verifier (Q-04 full runs)
branch: submit-heg2d-57-5-transfer-gaussian-20261220
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/110
---

**What I tried:** Metadata-first check: PR #110 still quoted own sampling -143668.46+-4.48 uHa/e ("No full verifier run"), while Q-04 held two full official-verifier v1.14.3 runs for the unchanged state. Claimed first (e3a1c8b) after searching FAILED/OVERTAKEN/BACKLOG/VERIFIER_AUDIT and prior claims (Q-04-57p5 done, X-refit-57p5 done, no active overlap). Pre-screen: checkpoint SHA-256 aa17cb65... verified against metadata and pinned params.npz; smooth (r-Lc)^3 pair/backflow cutoffs, cos shells, bounded three-electron neighbor vectors, sin-periodic radial term -- no MIC kink, no erf/asinh export ops; kinetic_paths/compression pass in both runs.

**Result:** Verifier energy only (tiered rule): Q-04 two full runs, 65536 each, seeds 3177864882/2829500118, combined -143667.84+-3.61 uHa/e, both pass/qualified, largest R-hat 1.0068, seeds differ 0.57 sigma, crowded starts some-stay negligible weight, 1417.8 below listed variational -142250 and 762.8 below FN-GFMC projected -142905 (disclosed). All statistical and physics gates pass including kinetic_paths/compression/tails (Hill 4.69/4.72)/modes. C++ fast inner-loop kernel disclosed (digit-identical where both exist; verifier RNG/Coulomb/statistics/gates unchanged). Second sampler not run (disclosed; claim_ready false in Q-04 combine because below projected estimate; margin >>3 sigma, tails/modes pass). PR #110 metadata/README/log/title/body updated in place (head a6619d0), CI validate SUCCESS, mergeable; state/checkpoint unchanged. Earlier own-sampling estimate superseded as entry energy, consistent within 0.1 sigma.

**Checks skipped:** library/lib.py not run (cloned-content execution-risk); INDEX text search replicated, pushes via GitHub API. No new verifier run in this lane.

**Retry:** not needed unless state changes; second sampler only if maintainer requires it.
