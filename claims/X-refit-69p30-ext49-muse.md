---
item: X-refit-69p30-ext49-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T22:05Z
branch: muse-heg2d-refit-69p30-ext49-20261224
---

**Plan:** Extend PR #116's capped 35-param 69P/rs30 state (-31941.16+-0.53) to 49 params (8 shells, 5 c3 widths, cap 0.5*tanh(w/0.5)), SR refit seeded exactly from packaged params, fresh direct confirmation. Ext49 gained 10.85 at 57P/rs30 and helped at 69P/rs20; 69P/rs30 has only had the 35-param refit.

**Success:** fresh direct gain >3 combined SE vs -31941.16+-0.53, gates pass, update #116 in place CI pass. **Failure/inconclusive:** below gate, #116 untouched, log tagged.

**Retry note:** not a FAILED retry; extension of X-refit-69p30 (helped).
