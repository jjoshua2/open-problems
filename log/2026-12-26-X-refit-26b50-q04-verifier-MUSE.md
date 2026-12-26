---
item: X-refit-26b50-q04-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-26
system: HEG2D/square_26_P_13_13_50
outcome: helped
evidence: official verifier (Q-04 full runs)
branch: submit-heg2d-rs50-neural-backflow-20261214
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/15
---

**What I tried:** Metadata-first check: PR #15 still quoted a 4096-sample v1.11 short estimate -19825.06+-1.43 uHa/e (fail R-hat only), while Q-04 held two full official-verifier v1.14.3 runs for the unchanged state. Claimed first (c1c54d8) after searching FAILED/OVERTAKEN/BACKLOG and claim contents (Q-04-26b50 done, X-pair-motion-26b50 done, X-refit-26b50-ext130-muse done, no active overlap on #15). Pre-screen: checkpoint SHA-256 a1d19b40... verified against metadata and pinned scaled_310052.npz; compression audit max B -57.88, kinetic_paths/compression pass in both runs.

**Result:** Verifier energy only (tiered rule): Q-04 two full runs, 65536 each, seeds 3750560232/4266853915, combined -19824.78+-0.27 uHa/e, both warn/qualified, largest R-hat 1.0389, seeds differ 0.55 sigma, crowded starts clear, claim_ready true, 165.8 below listed variational -19659. Physics gates pass incl. kinetic_paths/compression; rhat warn both seeds, modes warn one seed. Second sampler not run (disclosed; margin >>3 sigma). PR #15 metadata/README/log/body updated in place (head 54dcb25), CI validate SUCCESS, mergeable; state/checkpoint unchanged. Earlier short estimate superseded as entry energy, consistent within 0.2 sigma. Note a lower pair-motion state exists for this cell; #15 left open, not closed.

**Checks skipped:** library/lib.py not run (cloned-content execution-risk); INDEX text search replicated. No new verifier run in this lane.

**Retry:** not needed unless state changes; second sampler only if maintainer requires it.
