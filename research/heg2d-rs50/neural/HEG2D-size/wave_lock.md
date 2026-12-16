# Forecast before three new ensembles

All three use the same balanced 26/30 input and single compensation. No local fit. Source and shapes have been developed on earlier data, including 29 at 12. The new size tests use the polarized closed shell 45 and balanced 50 at 22. The stress test is polarized 37 at 10. Only these fresh trials count as prospective here.

Keep the widened core W. Replace H/3 by H times x for spin conversion, and H times x(1−x/3) for a matched source, with x=q²/4. This is the Gaussian width derivative and a variant with zero real-space curvature of its Gaussian source. The unit strength, profile and choice by source were selected retrospectively. Project the proposed profile onto H with the diagonal RPA metric over all resolved modes. Predict the unrefitted profile saves energy against H/3, and the full metric predicts the retrospective scalar optimum within .15. Measure the latter over [−1,1] and reject boundary minima. These two point criteria apply separately at each target. Also compare the profile with the projected coefficient itself, the fitted optimum, and the opposite profile. Magnitudes of gains are secondary predictions with no tolerance.

For I use the finite ideal shell oscillator, replacing the strain factor f by f(0)+S(q)[f(h)−f(0)]. A single spectator density contraction motivates this interpolation, which was selected using development results. Score within 3 µHa/e as for the earlier empirical power. Save all alternatives. For the shift in optimum use the old eight-shell projection within .10. For spectral cost changes use the previous complete strain model with tolerance max(2 µHa/e, 20% of forecast) for M and A and 3 for I. Report residual G even on failures.

| N, radius | Scalar | Saving vs third | I screened | I power | Shift | Change M | Change A | Change I |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 45, 22 | .613 | 7.83 | 53.47 | 52.42 | .649 | −24.89 | 20.14 | 1.06 |
| 50, 22 | .410 | 1.32 | 53.09 | 52.42 | .041 | .83 | −.41 | −.05 |
| 37, 10 | .551 | 7.67 | 143.68 | 150.00 | 1.017 | −89.61 | 70.89 | 2.33 |

Seeds 1780100, 1780200, 1780300 in row order. Same 24-chain long schedule and original safeguards as lock25.md, including independent starts, ESS, peak mass, rank and folded split diagnostics, pressure tests, chain deletion and blocking. Retain failed arms and exclude from claims. No restarts. Same paired estimator as projected.py and corner_change.py. A failed comparison does not invalidate another unflagged contrast.
