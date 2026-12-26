---
item: X-refit-57p20-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-26
system: HEG2D/square_57_P_57_0_20
outcome: helped
evidence: official verifier (Q-04 full runs)
branch: submit-heg2d-57-P-57-0-20-transfer-joint-sr-20261218
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/66
---

**What I tried:** Metadata-first check: PR #66 still quoted own sampling -46225.54+-3.01 uHa/e (no full verifier), while Q-04 held two full official-verifier v1.14.3 runs for the unchanged state. Claimed first (068e3fe) after searching FAILED/OVERTAKEN/BACKLOG and claim contents (Q-04-57p20 done, X-refit-57p20-muse done/helped, ext49 done/inconclusive, X-polarized-large-2d paused with 57 rs20 done on its own entry, no active overlap on #66). Pre-screen: checkpoint SHA-256 567edffb... verified against metadata and pinned params.npz; smooth (r-Lc)^3 / (1-r^2/Lc^2)^3 cutoffs, capped 0.5*tanh(w/0.5) crowding, no MIC kink, no erf/asinh; kinetic_paths/compression pass in both runs; audit status.csv row is a diagnostic screen (standard pair needed), not a flag on the Q-04 pair.

**Result:** Verifier energy only (tiered rule): Q-04 two full runs, 65536 each, seeds 3169298878/3405172983, combined -46223.11+-0.71 uHa/e, both pass/qualified, largest R-hat 1.0090, seeds differ 0.92 sigma, crowded some-stay negligible weight, 153.1 below listed variational -46070.0 and 38.1 below FN-GFMC projected -46185. All gates pass incl. kinetic_paths/compression/tails/modes. C++ fast inner-loop kernel disclosed (digit-identical where both exist; verifier RNG/Coulomb/statistics/gates unchanged). Second sampler not run (disclosed; margin >>3 sigma, tails/modes pass; Q-04 combine claim_ready false for that reason). PR #66 metadata/README/log/title/body updated in place (head 7504c17), CI validate SUCCESS, mergeable clean; state/checkpoint unchanged. Earlier own-sampling estimate superseded as entry energy, consistent within 0.8 sigma. Note: lower iterated-backflow entry for this cell exists from X-polarized-large-2d; #66 left open, not closed.

**Checks skipped:** library/lib.py not run (cloned-content execution-risk); INDEX text search replicated. No new verifier run in this lane.

**Retry:** not needed unless state changes; second sampler only if maintainer requires it for the below-projected-estimate flag.
