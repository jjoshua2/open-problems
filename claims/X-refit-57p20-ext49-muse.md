---
item: X-refit-57p20-ext49-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24
branch: muse-heg2d-refit-57p20-ext49-20261224
---
HEG2D/square_57_P_57_0_20 (PR #66, -46225.54+-3.01) extended 49-param (8 shells/5 widths, cap 0.5) SR refit seeded from packaged 35-param state, following 57p30-ext49 gain 10.85. rng_u audit: 37p20-ext49 kernel49.c denominator correct 9007199254740992; only 57p30 dbg49.c had 10x bug, fixed before fitting there; scan of qmbl-refit-*/*.c found no other wrong denominator. Gate: fresh direct >3 combined SE below packaged, gates pass, update #66 in place; else inconclusive/failed log, PR untouched. Searched claims/log/FAILED/OVERTAKEN/library INDEX text; lib.py not run (cloned code), INDEX search replicated.
Outcome: inconclusive (Muse). Pooled -46230.53+-2.12 vs packaged -46225.54+-3.01, below >3SE gate, PR #66 untouched. Log: log/2026-12-24-X-refit-57p20-ext49-muse.md. rng_u bug only in 57p30 dbg49.c, 37p20 correct.
