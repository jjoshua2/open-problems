---
item: X-refit-42b20-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-26
system: HEG2D/square_42_P_21_21_20
outcome: helped
evidence: official verifier (Q-04 full runs)
branch: submit-heg2d-42-P-21-21-20-rs20-three-body-20261217
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/48
---

**What I tried:** Metadata-first check: PR #48 still quoted own sampling -46332.0+-3.0 uHa/e, no full verifier, while Q-04 held two full official-verifier v1.14.3 runs (after the Dec 24 upgrade) for the unchanged state. Claimed first (829bad8) after searching FAILED/OVERTAKEN/BACKLOG and claim contents (Q-04-42b20 done, X-refit-42b20-muse done, no active overlap; lower pair-motion PR #347 open, #48 left open). Pre-screen: checkpoint SHA-256 c29a6155... verified against metadata/audit status; smooth (r-Lc)^3 / (1-r2/Lc2)^3 cutoffs, capped 0.5*tanh(w/0.5) crowding -- no MIC kink, no erf/asinh; VERIFIER_AUDIT not flagged.

**Result:** Verifier energy only (tiered rule): Q-04 two full runs, 65536 each, seeds 694721158/3800821837, combined -46331.88+-1.09 uHa/e, both warn/qualified, largest R-hat 1.0169, seeds differ 0.8 sigma, crowded clear, claim_ready true, 96.6 below listed patunz -46235.31. Rhat/tails warn both seeds, modes warn one seed; all physics gates pass incl. kinetic_paths/compression. Fast inner-loop kernel disclosed. Second sampler not run (disclosed, margin >>3 sigma). PR #48 metadata/README/log/title/body updated in place (head 43969b3), CI validate SUCCESS, mergeable; state/checkpoint unchanged. Own-sampling estimate superseded as entry energy, consistent within 0.04 sigma.

**Checks skipped:** library/lib.py not run (cloned-content execution-risk); INDEX text search replicated. No new verifier run in this lane.

**Retry:** not needed unless state changes.
