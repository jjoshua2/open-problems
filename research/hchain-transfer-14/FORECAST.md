# Prospective spacing transfer at 1.4 bohr

Use the [frozen power model](../hchain-102-multiplets/FORECAST.md) and [archived inputs](../hchain-102-multiplets/precursors.csv) unchanged. The spacing transfer tests the rule that chooses an exponent from the **target cell's two existing cheaper runs**. It does not assume R=1 and R=1.4 have the same exponent. The historical target D=121 is a solver log value. Positive gains below are reductions in µHa/atom from that value.

| Atoms | Source | Old D121 total Ha | Exponent | D160 forecast | D200 forecast |
|---:|---:|---:|---:|---:|---:|
| 70 | 392 | −35.792315655 | 3.789054 | 0.490592 | 0.639323 |
| 102 | 396 | −52.110509819 | 3.296770 | 1.073672 | 1.443509 |

Test the tight contraction of each stored two-site state, with new D121 controls. Start H70 afresh and transfer the H102 P200 spin singlet from 1 bohr into the new Löwdin basis by retaining the site tensors. Use the same cutoff pair as the archived reference. Report incomplete sweeps, failures and all scored budgets. Exclude additional single-site polishing from forecast scoring.

Alongside the original 1 µHa/atom threshold, require the forecast to beat predicting zero gain on average over the four points. Compare a fixed cubic and a fixed quartic law with identical inputs. Report signed errors, ratios and absolute errors individually. These related sizes share a single spacing. This is a solver study only.
