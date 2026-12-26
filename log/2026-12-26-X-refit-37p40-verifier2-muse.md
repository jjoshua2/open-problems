---
item: X-refit-37p40-verifier2-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-26
system: HEG2D/square_37_P_37_0_40
outcome: helped
evidence: Q-04 official verifier full runs, metadata-first update
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/17
---

Metadata-first: PR #17 still quoted 4096-sample verifier v1.11 -24452.75+-1.80 uHa/e, fail R-hat only, listed -24378.5+-4.0, while Q-04 full-checks log held two full official verifier v1.14.3 runs (65536 each) on the unchanged state. Claimed first (`1773d01`) after grepping all claim contents; ran `library/lib.py find backflow cusp`. Checkpoint SHA-256 verified (21f4c287...), smoothness pre-screen pass by prior inspection (smooth cutoffs, sin^2 periodic neural terms, smooth cap, no MIC kink).

Verifier energy only (tiered rule): combined **-24452.97+-0.29 uHa/e**, passes, largest R-hat 1.0126, rhat warn only, tails/modes pass, seeds differ 1.7 sigma, crowded starts clear, **74.5 below listed**. C++ fast inner-loop kernel disclosed (digit-identical where both exist; verifier RNG/Coulomb/statistics/gates unchanged). No --second (margin >>3 sigma, tails/modes pass). PR #17 metadata/README/log/body updated in place, head `d21a6dc`, CI validate SUCCESS, mergeable. Workspace qmbl-refit-next4-muse.
