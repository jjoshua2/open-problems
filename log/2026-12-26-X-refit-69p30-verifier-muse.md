---
item: X-refit-69p30-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-26
system: HEG2D/square_69_P_69_0_30
outcome: helped
evidence: official verifier (Q-04 full runs)
branch: submit-heg2d-69-30-transfer-gaussian-20261220
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/116
---

**What I tried:** Metadata-first check: PR #116 still quoted own sampling -31941.16+-0.53 uHa/e ("No full verifier run"), while Q-04 held two full official-verifier v1.14.3 runs for the unchanged state. Claimed first (59ded53) after searching FAILED/OVERTAKEN/BACKLOG, library INDEX and all claim contents (Q-04-69p30, X-refit-69p30, X-refit-69p30-ext49-muse all done; paused X-q15-checks-169 rs30 is 169 electrons, no active overlap). Pre-screen: checkpoint SHA-256 f89f6d10... verified against metadata and pinned params.npz; smooth (r-Lc)^3 pair/backflow cutoffs, cos/sin periodic shells, image-summed Gaussian three-electron term with capped 0.5*tanh(w/0.5) crowding, erf via erfc Chebyshev (no mhlo.erf/asinh) -- no MIC kink; kinetic_paths/compression pass in both runs.

**Result:** Verifier energy only (tiered rule): Q-04 two full runs, 65536 each, seeds 745233511/3237226374, combined -31941.92+-0.28 uHa/e, both warn/qualified, largest R-hat 1.0118, seeds differ 0.70 sigma, 89.4 below listed variational -31852.5. All physics gates pass including kinetic_paths/compression; tails/modes pass; claim_ready true in Q-04 combine. Second sampler not run (disclosed; margin >>3 sigma). Fast inner-loop kernel as in Q-04 scorecards (kernel_check max rel. kinetic diff ~1.3e-07; verifier RNG/Coulomb/statistics/gates unchanged). PR #116 metadata/README/log/title/body updated in place (head 7d1d64e), CI validate SUCCESS, mergeable; state/checkpoint unchanged. Earlier own-sampling estimate superseded as entry energy, consistent within 1.3 sigma. Lower iterated-backflow PR #444 open for same cell; #116 left open, not closed.

**Checks skipped:** library/lib.py not run (cloned-content execution-risk); INDEX text search replicated, pushes via GitHub API. No new verifier run in this lane.

**Retry:** not needed unless state changes; second sampler only if maintainer requires it.
