---
item: X-refit-58b50-q04-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-26
system: HEG2D/square_58_P_29_29_50
outcome: helped
evidence: official verifier (Q-04 full runs)
branch: submit-heg2d-58-P-29-29-50-extended-sjb-20261215
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/19
---

**What I tried:** Metadata-first check: PR #19 still quoted a 4096-sample v1.11 short estimate -19773.25+-1.94 uHa/e (fail R-hat only), while Q-04 held two full official-verifier v1.14.3 runs for the unchanged state. Claimed first (a97dba9) after searching FAILED/OVERTAKEN/BACKLOG and claim contents (Q-04-58p50 done, X-refit-58b50 done/no better state, no active overlap on #19). Pre-screen: checkpoint SHA-256 be702cfb... verified against metadata and pinned params.npz; smooth capped displacement term, compression audit max B -245, kinetic_paths/compression pass in both runs.

**Result:** Verifier energy only (tiered rule): Q-04 two full runs, 65536 each, seeds 1860958994/3731446416, combined -19776.31+-0.34 uHa/e, both warn/qualified, largest R-hat 1.0210, seeds differ 0.34 sigma, crowded some-stay negligible weight, 125.8 below listed variational -19650.5 and 13.8 below FN-GFMC projected -19762.5. Physics gates pass incl. kinetic_paths/compression; modes/rhat warn both seeds. C++ fast inner-loop kernel disclosed (digit-identical where both exist; verifier RNG/Coulomb/statistics/gates unchanged). Second sampler not run (disclosed; margin >>3 sigma, claim_ready false in Q-04 combine because below projected estimate). PR #19 metadata/README/log/body updated in place (head a972728), CI validate SUCCESS, mergeable; state/checkpoint unchanged. Earlier short estimate superseded as entry energy, consistent within 1.6 sigma.

**Checks skipped:** library/lib.py not run (cloned-content execution-risk); INDEX text search replicated. No new verifier run in this lane.

**Retry:** not needed unless state changes; second sampler only if maintainer requires it.
