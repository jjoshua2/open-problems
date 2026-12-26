# Isolate the product that multiplied the odd response

26 December 2026. [The full fit](PARTS.md) missed the three transfer tests. We then [kept the original pooled coefficients](parts_ablate.py) and enabled individual blocks from the frozen product fit. This is retrospective. Only one of the five added channel groups in [the table](parts_ablate.csv) gave positive central gains in all five bridge groups. It adds just the thirteen products of the bounded channel with 2q. The odd label describes the original q as a function of r. The product need not be odd.

| Gain vs old pooled ratio, millionths of t/site | 6×16 first | 6×32 first | 6×16 repeat | 6×16 newenv | 6×32 newenv |
|---|---:|---:|---:|---:|---:|
| All 39 channel terms with old pooled terms | 8.13 ± 2.77 | 8.13 ± 2.58 | −4.82 ± 3.27 | −1.92 ± 2.72 | 3.09 ± 2.11 |
| 13 products with 2q | 0.51 ± 1.21 | 3.64 ± 0.82 | 0.80 ± 1.45 | 0.36 ± 1.20 | 1.80 ± 0.79 |

**Follow-up before using the direct samples.** Freeze the original pooled terms plus indices 15 through 27 inclusive in the zero-based product list, dropping all other fitted terms. Test against the old pooled ratio on both [direct archives](DIRECT.md). Require three paired SE per cell for a two-cell improvement. Keep the original full fit as a control. No tuning, no pooling with bridge data and no change to entries. The direct samples are from the raw squared states. Their earlier paired estimates for the old ratio are known and must be reproduced.
