# Frozen follow-up on cubic 14 at rs = 40

Use the original 510253 and 510254 training samples for the mean of each
feature. Keep the three original coefficients from closure3-frozen.json
unchanged. For each subset S use U = tanh(sum over S of a_i (F_i − mean_i)).
Measure energy changes in microhartree per electron, new minus parent.
The original fit and pilot data stay out of the fresh estimates.

Primary contrast is the **two charge terms** (4,6,6) and (8,8,8) together versus #51.
Secondary contrasts are the original full fit versus parent and the incremental
effect of adding the mixed-spin term to charge. Other subsets are exploratory.
Use the ratio estimator with gradient cost as primary. Also report the local
energy estimator, leave-chain-out influence, time halves, mixing and weight overlap.
Compare the original four held-out results by term to diagnose scatter.
Use distinct chain means to estimate uncertainty within a run. Combine the
four new runs with equal weights. Also compare to the standard error across
the four run means. Require a gain of two standard errors on both measures,
agreement in sign across the two move families and no clear contradiction
from direct local energies. No absolute score or record follows.

Fresh samples use sample.py 51 with seeds 510260 and 510261 collective,
510262 and 510263 single, each with 64 chains, 1536 draws and 14 moves
between draws, starting from uniform positions. Keep all completed runs.
No further tuning on these runs counts as confirmation.
