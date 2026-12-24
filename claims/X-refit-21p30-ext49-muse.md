---
item: X-refit-21p30-ext49-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: open
claimed: 2026-12-24T22:20Z
branch: muse-heg2d-refit-21p30-ext49-20261224
---

**Plan:** Extend the 35-param capped three-electron SJB 21P/rs30 candidate (fresh -32041.91+-1.19, failed vs PR #38) to 49 params (8 plane-wave shells, 5 c3 widths, cap 0.5*tanh(w/0.5)), SR refit seeded exactly from that candidate (extra coeffs zero), fresh direct confirmation. Ext49 gained 10.85 at 57P/rs30 and ~15 paired at 69P/rs20; retry difference vs X-refit-21p30-muse (failed) is the extension shells/widths that lane's retry note called for. Searched README/BACKLOG/FAILED/OVERTAKEN/library INDEX text; library/lib.py not run (cloned index execution-risk), INDEX search replicated.

**Success:** fresh direct >3 combined SE below PR #38 claim -32049.73+-3.34 (and below listed -32017.13), gates pass (rng_u, Ewald/Madelung, parity/FD, cusp, squeeze/crowded), update #38 in place CI pass. **Failure/inconclusive:** below gate, #38 untouched, log tagged Muse/Muse Spark 1.3.
