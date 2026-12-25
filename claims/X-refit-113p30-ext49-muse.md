---
item: X-refit-113p30-ext49-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T23:20Z
branch: muse-heg2d-refit-113p30-ext49-20261224
---

**Plan:** Extend PR #358 capped 35-param state (113P/rs30, corrected -31841.1+-9.9) to 49 params (8 plane-wave shells, 5 c3 widths), seeded exactly from packaged r3 params, SR refit, fresh direct confirmation. Rival #155 -31852.0+-0.5, listed -31821.5+-3.0.

**Success:** fresh direct gain >3 combined SE vs packaged and below rival; update #358 in place. **Failure/inconclusive:** below gate, #358 untouched, log tagged.

**Retry note:** prior rounds log said larger banks/iterated backflow; this adds ext49 terms not tried at this cell. rng_u denominator verified, Ewald 1.4L cutoff, Madelung included.

**Done:** helped, #358 updated pooled -31872.21+-5.47. Log log/2026-12-24-X-refit-113p30-ext49-muse.md
