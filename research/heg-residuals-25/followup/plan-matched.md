# Matched amplitudes and the discrepancy between estimators

On 510270 and 510271 both estimators favored the wider cubic state.
Within that state, dropping the opposite-spin component of K10 cost
about 0.075 by gradient cost and 0.164 by direct local energy in µHa/e.
Dropping the same-spin component had a very small effect. Its coefficient
was already small, so those two deletions alone cannot isolate spin preference.

Use four unused #51 seeds 510290–510293, 96 chains × 2048 draws,
14 proposals between draws, collective for the first two, single-electron
for the last two. Keep all runs. Do not use these results for another fit.
Use the same original parent, frozen radial3 model and training means.
Compare K10 amplitudes at the same magnitude. The profile is a tent in
reciprocal integer length, centered at 5 and vanishing at 4.5 and 5.5.

Let d = (c_K10 − s_K10)/2. Replace only these coefficients before centering
and applying tanh. Use (d,−d) for opposite spins, (d,d) and (−d,−d) for the
two signs of the same-spin term, (−d,d) for the reversed opposite-spin
term, and (0,0) as a reference. Also retain the full model versus #51
and the exact old deletion comparison.

Primary test is whether (d,−d) lowers energy versus (0,0), with two chain
errors and agreement in direction between move families and between
the two estimators. Compare to both signs of the like-spin term.
Report uncertainty on direct minus gradient cost using their shared
chains. Check whether the earlier difference persists on the new data.
Treat these as finite-cell tests of the ansatz only.
