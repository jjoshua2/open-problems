---
item: X-pair24-249-approved-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: helped
date: 2026-12-27
---

Mark approved research-index df857c9 verify.py upstream pair for #249; new research runs use research-stable 2.6 (launcher pin 4014328, upstream 83528b6). Claimed at c213201. Target PR #249 HEG2D/square_21_P_21_0_10 checkpoint f5e127b2, sole open entry, head a4edd18 untouched throughout.

Full pair attempts (seeds 2026122749/2026122750): chunk-size 4 progress 4096/65536 in 846 s; default chunk 4096/65536 in 759.9 s and 8192/65536 in 1269.9 s. Rate exceeds 2 h cap per sampler on this VM; stopped, no scorecard, disclosed in entry.

Reduced second sampler (tiered rule): unchanged upstream verifier v1.14.3 via 2.6 launcher, `verify.py --upstream score --second`, seed 2026122750, 16384 samples: -0.085421316 +- 5.57e-06 Ha/e, warn/qualified, all physics gates pass including kinetic_paths/compression, tails/modes pass, rhat/ess warn. Combined with #249 first sampler -0.085413062 +- 4.95e-06 (agreement 1.11 sigma): -0.085416707 +- 3.70e-06 Ha/e, 29.0 uHa/e below listed patunz -0.08538770. Reduced-budget first+second pair, not a full standard pair.

New PR #594 opened superseding #249 untouched, CI validate/comment/dispatch SUCCESS, mergeable, in review: https://github.com/quantum-many-body-leaderboard/open-problems/pull/594
