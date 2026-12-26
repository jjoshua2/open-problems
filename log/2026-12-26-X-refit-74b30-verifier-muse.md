---
item: X-refit-74b30-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-26
system: HEG2D/square_74_P_37_37_30
outcome: helped
evidence: official verifier (Q-04 full runs)
branch: submit-heg2d-74-30-transfer-flat-layer2-20261220
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/95
---

**What I tried:** Metadata-first check: PR #95 still quoted own direct sampling -31907.45+-0.23 uHa/e ("No complete verifier measurement"), while Q-04 held two full official-verifier v1.14.3 runs for the unchanged state. Claimed first (150cc55) after searching FAILED/OVERTAKEN/BACKLOG, library INDEX and relevant claim contents (Q-04-74p30 done, X-package-74-crowding done, X-r74-muse done/#95 untouched, broad pair-motion claims covering 74/rs30 done). Pre-screen: checkpoint SHA-256 924f3def... verified against metadata and pinned checkpoint.npz; smooth (dist-rc)^3 pair/backflow cutoff, (1-t)^3 short-range cutoff, cos/sin periodic shells and smooth periodic Gaussian crowding -- no MIC kink, arcsinh in log form, no erf/asinh; kinetic_paths/compression pass in both runs.

**Result:** Verifier energy only (tiered rule): Q-04 two full runs, 65536 each, seeds 117563880/461343349, combined -31907.46+-0.49 uHa/e, both warn/qualified, largest R-hat 1.0281, seeds differ 0.35 sigma, 245.5 below listed variational -31662.0. All physics gates pass including kinetic_paths/compression; rhat/modes warn both seeds, tails warn first seed (Hill 2.83/3.76); claim_ready true in Q-04 combine. Second sampler not run (disclosed; margin >>3 sigma). Fast inner-loop kernel as in Q-04 scorecards (kernel_check max rel. kinetic diff ~2e-15; verifier RNG/Coulomb/statistics/gates unchanged). PR #95 metadata/README/log/title/body updated in place (head 7860734), CI validate SUCCESS, mergeable clean; state/checkpoint unchanged. Earlier own direct estimate superseded as entry energy, consistent within 0.1 sigma. Lower pair-motion PR #349 open for same cell; #95 left open, not closed.

**Checks skipped:** library/lib.py not run (cloned-content execution-risk); INDEX text search replicated, pushes via GitHub API. No new verifier run in this lane.

**Retry:** not needed unless state changes; second sampler only if maintainer requires it.
