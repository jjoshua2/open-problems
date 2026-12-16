# Untouched polarized 29 and 37 at 25

Use the normalized single 26 input at both target sizes. No local pilot. Data from 20, 30, 35 and 40 have been seen for development, with 35 only for 29. The shell projection of the change from doubled to single radial compensation predicts a shift of the minimizing long multiplier at fixed widened core. Estimate the continuous empirical minimum separately on normalized and doubled using the saved quadratic integrands and exact weight changes on [-1,1]. Require positive unflagged support on both minima, and report each selected minimum as retrospective. Primary test is the shift within .10 of the prediction. Another primary check is the paired energy saving on normalized by using the projected shift itself instead of 1/3, expect positive at each. The shift equals the absolute optimum only if the previous optimum was zero. That extra hypothesis is based on near-zero development results for some spin-converted cases and could easily fail. The projection is not intended as an absolute rule at zero compensation change.

Secondary forecasts from predicted25.json, units µHa/e. Predict the normalization by filter interaction at 1/3 with the combined long RPA projection and short HNC conditional closure to within 1.5. Report the long-only interaction and width-only interaction separately. Predict original spectral motion by amplitude I within 3. The gain-vs-third numbers are estimates from quadratic curvature, no tolerance beyond sign.

| N | Shift and trial coefficient | Gain vs third | Full interaction | Long only | Width only | I |
|---|---:|---:|---:|---:|---:|---:|
|29|.6946|3.01|7.64|10.68|−3.05|44.21|
|37|.6185|1.76|7.05|8.93|−1.88|44.21|

Seeds 1770100 and 1770200, 24 alternating uniform and .14-compressed starts, warmup 4800, stride 64, 80 retained, no restarts. Keep all previous safeguards, movement, weight ESS fraction >=.15, maximum chain weight <=.25, split rank and folded R-hat <=1.05, time and start split discrepancies <=3 combined SE and negative volume-adjusted compression probes. Keep all failures and do not pool rejected arms. Paired errors use the maximum of blocks and chain jackknife. Nonlinear optima use delete-chain jackknife.
