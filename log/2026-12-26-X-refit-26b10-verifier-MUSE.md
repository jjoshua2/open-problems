---
item: X-refit-26b10-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-26
system: HEG2D/square_26_P_13_13_10, upstream PR #45
outcome: helped
evidence: Q-04 two full official verifier v1.14.3 runs (65536 each), tiered rule
branch: submit-heg2d-26-P-13-13-10-three-body-20261217
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/45
---

Metadata-first: PR #45 still quoted own-sampling -85533.3+-20.9 uHa/e
(no full verifier), while Q-04 held two full official-verifier runs for the
unchanged state. Claimed first after grepping all 484 claim contents
(Q-04-26b10 done, X-refit-26b10-muse done, no active overlap; lower
pair-motion PR #303 open same cell, #45 left open). library/lib.py not run
(cloned-content execution-risk); INDEX text search replicated.

Pre-screen: checkpoint SHA-256 990a57bd... verified against metadata;
smooth (r-Lc)^3 / (1-r^2/Lc^2)^3 cutoffs, cos/sin periodic shells, no MIC
kink, no erf/asinh; not flagged in VERIFIER_AUDIT.md.

Verifier energy only: Q-04 seeds 216033114/2765830152, combined
-85505.50+-3.39 uHa/e, both warn/qualified, largest R-hat 1.0090, seeds
differ 0.2 sigma, crowded clear, claim_ready true, 169.3 below listed
patunz -85336.25. Tails warn both (Hill 2.57/2.94); modes/ess/rhat pass;
physics gates pass incl. kinetic_paths/compression. Fast inner-loop kernel
disclosed; second sampler not run, disclosed. Own estimate superseded,
consistent within 1.3 sigma.

PR #45 metadata/README/log/title/body updated in place (head 1b716006),
CI validate SUCCESS, mergeable. State/checkpoint unchanged.
